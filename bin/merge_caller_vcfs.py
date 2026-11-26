#!/usr/bin/env python3
"""Merge normalised VCFs from several variant callers and UMI modes into one VCF.

Each input is given as CALLER:MODE:PATH, for example Mutect:umi2:mutect.vcf.gz.
Records are matched on CHROM, POS, REF and ALT, so inputs should first go
through `bcftools norm -m -`. Variants that callers write differently, such as
a complex VarDict call that Mutect2 splits into SNVs, stay separate records.

What the merged record holds:
  * FORMAT GT:AD:AF:DP:SB first. These are means across the callers of the
    first UMI mode that called the variant (CORE_MODE), computed the same way
    for every caller: AF = alt / (ref + alt) from allele counts.
  * Per UMI mode means (for example U2_AD, U2_VAF, U2_DP, U2_SB, U2_SOR).
  * Per caller and mode (for example MT_U2_ for Mutect2 in umi2 mode): the
    harmonised AD, VAF, DP, SB and SOR, every native FORMAT field, every native
    INFO field, the caller's own FILTER and QUAL.
  * INFO CALLERS, NCALLERS, NPASS and the per-mode equivalents, plus MPOS,
    the mean read position of the alt reads (Mutect2 MPOS, VarDict PMEAN),
    and CALLER_FLAGS, every filter a caller applied, with caller and mode
    (for example MT_U2:strand_bias|weak_evidence,VD_ST:p8).
  * FILTER is PASS when at least --min-pass-callers different callers report
    PASS in at least one UMI mode, no caller applied a filter listed in
    --veto-filters and, with --required-mode, some caller reported the variant
    in that mode. Otherwise FILTER gives the reasons: the veto filters; a
    filter such as StrictOnly when the variant was found only in other modes;
    and, without enough passing callers, LowCallerSupport plus the filters the
    callers applied.

Only the Python standard library is used, so the script runs in any image
with Python 3.6 or newer.
"""

import argparse
import gzip
import math
import re
import sys
from collections import OrderedDict

KNOWN_CALLERS = OrderedDict([
    ("mutect", ("MT", "Mutect")),
    ("mutect2", ("MT", "Mutect")),
    ("vardict", ("VD", "VarDict")),
    ("lofreq", ("LF", "LoFreq")),
])
KNOWN_MODES = OrderedDict([
    ("umi2", ("U2", "umi2")),
    ("strict", ("ST", "strict")),
])
CALLER_PRIORITY = ["MT", "VD", "LF"]
# Harmonised per-source FORMAT fields replace these native fields when the
# native field carries the same numbers.
NATIVE_DUPLICATES = {
    "MT": {"GT", "AD", "DP", "SB"},
    "VD": {"GT", "AD", "DP"},
}
LOW_SUPPORT_FILTER = "LowCallerSupport"


# --------------------------------------------------------------------------
# Small VCF reader
# --------------------------------------------------------------------------

def open_text(path):
    if path.endswith(".gz") or path.endswith(".bgz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_struct(body):
    """Parse the inside of ##INFO=<...> into an ordered dict."""
    out = OrderedDict()
    i, n = 0, len(body)
    while i < n:
        eq = body.find("=", i)
        if eq == -1:
            break
        key = body[i:eq].strip()
        i = eq + 1
        if i < n and body[i] == '"':
            i += 1
            chars = []
            while i < n:
                c = body[i]
                if c == "\\" and i + 1 < n:
                    chars.append(body[i + 1])
                    i += 2
                    continue
                if c == '"':
                    i += 1
                    break
                chars.append(c)
                i += 1
            value = "".join(chars)
        else:
            comma = body.find(",", i)
            comma = n if comma == -1 else comma
            value = body[i:comma]
            i = comma
        out[key] = value
        if i < n and body[i] == ",":
            i += 1
    return out


class VcfHeader(object):
    def __init__(self):
        self.info = OrderedDict()      # ID -> dict(Number, Type, Description)
        self.format = OrderedDict()
        self.filter = OrderedDict()    # ID -> Description
        self.contigs = []              # raw ##contig lines
        self.alts = []                 # raw ##ALT lines
        self.other = []                # (key, value) of other ## lines
        self.samples = []


META_RE = re.compile(r"^##([^=]+)=(.*)$")


def read_vcf(path):
    """Return (header, records). Records are dicts with the raw columns."""
    header = VcfHeader()
    records = []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                match = META_RE.match(line)
                if not match:
                    continue
                key, value = match.group(1), match.group(2)
                if key in ("INFO", "FORMAT") and value.startswith("<"):
                    fields = parse_struct(value[1:-1])
                    target = header.info if key == "INFO" else header.format
                    target[fields.get("ID", "")] = fields
                elif key == "FILTER" and value.startswith("<"):
                    fields = parse_struct(value[1:-1])
                    header.filter[fields.get("ID", "")] = fields.get("Description", "")
                elif key == "contig":
                    header.contigs.append(line)
                elif key == "ALT":
                    header.alts.append(line)
                elif key != "fileformat":
                    header.other.append((key, value))
                continue
            if line.startswith("#CHROM"):
                header.samples = line.split("\t")[9:]
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                raise ValueError("%s: malformed VCF line: %s" % (path, line[:80]))
            records.append(cols)
    return header, records


def parse_info(text):
    info = OrderedDict()
    if text in (".", ""):
        return info
    for item in text.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = True
    return info


def parse_sample(fmt_text, sample_text):
    fmt = OrderedDict()
    if fmt_text is None or fmt_text in (".", ""):
        return fmt
    keys = fmt_text.split(":")
    values = sample_text.split(":") if sample_text is not None else []
    for idx, key in enumerate(keys):
        fmt[key] = values[idx] if idx < len(values) else "."
    return fmt


def slice_allele_value(value, number, alt_index):
    """Pick one ALT allele's entries from a Number=A or Number=R value."""
    if value is True or value is None:
        return value
    parts = value.split(",")
    if number == "A" and len(parts) > alt_index:
        return parts[alt_index]
    if number == "R" and len(parts) > alt_index + 1:
        return ",".join([parts[0], parts[alt_index + 1]])
    return value


def split_multiallelic(cols, header):
    """Yield (alt, info, fmt) for each ALT allele of a record."""
    alts = cols[4].split(",")
    info = parse_info(cols[7])
    fmt = parse_sample(cols[8] if len(cols) > 8 else None, cols[9] if len(cols) > 9 else None)
    if len(alts) == 1:
        yield alts[0], info, fmt
        return
    for idx, alt in enumerate(alts):
        sub_info = OrderedDict()
        for key, value in info.items():
            number = header.info.get(key, {}).get("Number")
            if number == "G":
                continue
            sub_info[key] = slice_allele_value(value, number, idx)
        sub_fmt = OrderedDict()
        for key, value in fmt.items():
            number = header.format.get(key, {}).get("Number")
            if number == "G":
                continue
            sub_fmt[key] = slice_allele_value(value, number, idx)
        yield alt, sub_info, sub_fmt


# --------------------------------------------------------------------------
# Harmonised metrics
# --------------------------------------------------------------------------

def int_list(value):
    if value is None or value is True:
        return None
    try:
        return [int(round(float(x))) for x in str(value).split(",")]
    except ValueError:
        return None


def first_int(value):
    numbers = int_list(value)
    return numbers[0] if numbers else None


def first_float(value):
    if value is None or value is True:
        return None
    try:
        return float(str(value).split(",")[0])
    except ValueError:
        return None


def strand_odds_ratio(sb):
    """GATK's StrandOddsRatio on ref_fwd, ref_rev, alt_fwd, alt_rev."""
    ref_fwd, ref_rev, alt_fwd, alt_rev = [float(x) + 1.0 for x in sb]
    ratio = (ref_fwd * alt_rev) / (ref_rev * alt_fwd)
    symmetrical = ratio + 1.0 / ratio
    ref_ratio = min(ref_fwd, ref_rev) / max(ref_fwd, ref_rev)
    alt_ratio = min(alt_fwd, alt_rev) / max(alt_fwd, alt_rev)
    return math.log(symmetrical) + math.log(ref_ratio) - math.log(alt_ratio)


def harmonise(caller, info, fmt):
    """Return AD [ref, alt], DP, SB [ref_fwd, ref_rev, alt_fwd, alt_rev], VAF."""
    ad = int_list(fmt.get("AD"))
    ad = ad[:2] if ad and len(ad) >= 2 else None
    dp = first_int(fmt.get("DP"))
    sb = None
    if caller == "VD":
        rd, ald = int_list(fmt.get("RD")), int_list(fmt.get("ALD"))
        if rd and ald and len(rd) == 2 and len(ald) == 2:
            sb = rd + ald
    if sb is None:
        fmt_sb = int_list(fmt.get("SB"))
        if fmt_sb and len(fmt_sb) == 4:
            sb = fmt_sb
    dp4 = int_list(info.get("DP4"))
    if dp4 and len(dp4) == 4:
        if sb is None:
            sb = dp4
        if ad is None:
            ad = [dp4[0] + dp4[1], dp4[2] + dp4[3]]
    if dp is None:
        dp = first_int(info.get("DP"))
    vaf = None
    if ad and ad[0] + ad[1] > 0:
        vaf = ad[1] / float(ad[0] + ad[1])
    elif "AF" in fmt:
        vaf = first_float(fmt.get("AF"))
    elif "AF" in info:
        vaf = first_float(info.get("AF"))
    return {"AD": ad, "DP": dp, "SB": sb, "VAF": vaf}


def read_position(call):
    """Distance of alt reads from the read end: Mutect2 MPOS or VarDict PMEAN."""
    key = "PMEAN" if call.source.caller == "VD" else "MPOS"
    return first_float(call.info.get(key))


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / float(len(values)) if values else None


def mean_metrics(calls):
    """Average harmonised metrics over a list of calls."""
    ads = [c.metrics["AD"] for c in calls if c.metrics["AD"]]
    sbs = [c.metrics["SB"] for c in calls if c.metrics["SB"]]
    out = {
        "AD": [mean([a[0] for a in ads]), mean([a[1] for a in ads])] if ads else None,
        "DP": mean([c.metrics["DP"] for c in calls]),
        "VAF": mean([c.metrics["VAF"] for c in calls]),
        "SB": [mean([s[i] for s in sbs]) for i in range(4)] if sbs else None,
    }
    return out


def fmt_float(value, digits=5):
    if value is None:
        return "."
    text = "%.*g" % (digits, value)
    return text


def fmt_int_list(values):
    if not values:
        return "."
    return ",".join(str(int(round(v))) for v in values)


def fmt_int(value):
    return "." if value is None else str(int(round(value)))


# --------------------------------------------------------------------------
# Merge
# --------------------------------------------------------------------------

def normalise_mode(mode_name):
    """Return the short code and the label of a UMI mode, e.g. ('U2', 'umi2')."""
    mkey = mode_name.lower()
    if mkey in KNOWN_MODES:
        return KNOWN_MODES[mkey]
    return re.sub(r"[^A-Za-z0-9]", "", mode_name).upper()[:2], mode_name


def only_filter_name(modes, mode_labels):
    """FILTER for a variant found only in the given modes, e.g. StrictOnly."""
    return "".join(mode_labels[m][:1].upper() + mode_labels[m][1:] for m in modes) + "Only"


class Source(object):
    def __init__(self, caller_name, mode_name, path):
        ckey = caller_name.lower()
        if ckey in KNOWN_CALLERS:
            self.caller, self.caller_label = KNOWN_CALLERS[ckey]
        else:
            self.caller, self.caller_label = re.sub(r"[^A-Za-z0-9]", "", caller_name).upper()[:2], caller_name
        self.mode, self.mode_label = normalise_mode(mode_name)
        self.prefix = "%s_%s" % (self.caller, self.mode)
        self.path = path
        self.header = None


class Call(object):
    def __init__(self, source, cols, alt, info, fmt):
        self.source = source
        self.id = cols[2]
        self.qual = cols[5]
        filters = cols[6]
        self.filters = ["PASS"] if filters in ("PASS", ".", "") else filters.split(";")
        self.passed = self.filters == ["PASS"]
        self.info = info
        self.fmt = fmt
        self.metrics = harmonise(source.caller, info, fmt)


class Definitions(object):
    """Collects INFO/FORMAT/FILTER definitions for the keys actually written."""

    def __init__(self):
        self.info = OrderedDict()
        self.format = OrderedDict()
        self.filter = OrderedDict()
        self.comma_strings = set()

    @staticmethod
    def _add(store, key, number, vtype, description):
        if key not in store:
            store[key] = [number, vtype, description]

    def add_info(self, key, number, vtype, description):
        self._add(self.info, key, number, vtype, description)

    def add_format(self, key, number, vtype, description):
        self._add(self.format, key, number, vtype, description)

    def add_filter(self, key, description):
        if key not in self.filter:
            self.filter[key] = description
        elif description and description not in self.filter[key]:
            self.filter[key] = self.filter[key] + "; " + description

    def note_value(self, store_name, key, value):
        if isinstance(value, str) and "," in value:
            self.comma_strings.add((store_name, key))

    def lines(self):
        out = []
        for key, desc in self.filter.items():
            out.append('##FILTER=<ID=%s,Description="%s">' % (key, escape(desc)))
        for store_name, store in (("INFO", self.info), ("FORMAT", self.format)):
            for key, (number, vtype, desc) in store.items():
                if vtype == "String" and number == "1" and (store_name, key) in self.comma_strings:
                    number = "."   # Values contain commas; Number=1 parsers would cut them.
                out.append('##%s=<ID=%s,Number=%s,Type=%s,Description="%s">'
                           % (store_name, key, number, vtype, escape(desc)))
        return out


def escape(text):
    return str(text).replace("\\", "\\\\").replace('"', '\\"')


def source_definition(source, store, key, default_number="."):
    found = store.get(key)
    if found:
        number = found.get("Number", default_number)
        vtype = found.get("Type", "String")
        desc = found.get("Description", "")
    else:
        number, vtype, desc = default_number, "String", "Not declared in the caller's header"
    return number, vtype, "[%s %s] %s" % (source.caller_label, source.mode_label, desc)


def contig_order(sources):
    for source in sources:
        if source.header.contigs:
            names = []
            for line in source.header.contigs:
                match = re.search(r"ID=([^,>]+)", line)
                if match:
                    names.append(match.group(1))
            return source.header.contigs, names
    return [], []


def build(sources, sample, min_pass, defs, warn, veto=frozenset(), required_mode=None):
    variants = OrderedDict()
    for source in sources:
        header, rows = read_vcf(source.path)
        source.header = header
        seen = set()
        for cols in rows:
            for alt, info, fmt in split_multiallelic(cols, header):
                key = (cols[0], int(cols[1]), cols[3], alt)
                if key in seen:
                    warn("%s: duplicate record %s:%d %s>%s kept once" % (source.prefix, key[0], key[1], key[2], key[3]))
                    continue
                seen.add(key)
                variants.setdefault(key, []).append(Call(source, cols, alt, info, fmt))

    mode_order = []
    for source in sources:
        if source.mode not in mode_order:
            mode_order.append(source.mode)
    caller_order = [c for c in CALLER_PRIORITY]
    for source in sources:
        if source.caller not in caller_order:
            caller_order.append(source.caller)
    labels = {s.caller: s.caller_label for s in sources}
    mode_labels = {s.mode: s.mode_label for s in sources}

    merged = []
    for key, calls in variants.items():
        calls.sort(key=lambda c: (caller_order.index(c.source.caller), mode_order.index(c.source.mode)))
        by_mode = OrderedDict((m, [c for c in calls if c.source.mode == m]) for m in mode_order)
        by_mode = OrderedDict((m, cs) for m, cs in by_mode.items() if cs)
        callers = [c for c in caller_order if any(x.source.caller == c for x in calls)]
        passing = [c for c in caller_order if any(x.source.caller == c and x.passed for x in calls)]
        core_mode = next(iter(by_mode))
        core = mean_metrics(by_mode[core_mode])

        info = OrderedDict()
        info["CALLERS"] = ",".join(labels[c] for c in callers)
        for mode, mode_calls in by_mode.items():
            info["CALLERS_" + mode_labels[mode].upper()] = ",".join(labels[c.source.caller] for c in mode_calls)
        info["NCALLERS"] = str(len(callers))
        info["NPASS"] = str(len(passing))
        for mode, mode_calls in by_mode.items():
            info["NPASS_" + mode_labels[mode].upper()] = str(sum(1 for c in mode_calls if c.passed))
        flags = ["%s:%s" % (c.source.prefix, "|".join(f for f in c.filters if f != "PASS"))
                 for c in calls if not c.passed]
        if flags:
            info["CALLER_FLAGS"] = ",".join(flags)
        info["CORE_MODE"] = mode_labels[core_mode]
        position = mean([read_position(c) for c in by_mode[core_mode]])
        if position is not None:
            info["MPOS"] = fmt_float(position, 4)
        for call in calls:
            src = call.source
            info[src.prefix + "_FILTER"] = ",".join(call.filters)
            defs.add_info(src.prefix + "_FILTER", ".", "String", "[%s %s] FILTER column of the caller" % (src.caller_label, src.mode_label))
            if call.qual not in (".", ""):
                info[src.prefix + "_QUAL"] = call.qual
                defs.add_info(src.prefix + "_QUAL", "1", "Float", "[%s %s] QUAL column of the caller" % (src.caller_label, src.mode_label))
            for ikey, ivalue in call.info.items():
                out_key = src.prefix + "_" + ikey
                info[out_key] = ivalue
                if ivalue is True:
                    defs.add_info(out_key, "0", "Flag", source_definition(src, src.header.info, ikey)[2])
                else:
                    number, vtype, desc = source_definition(src, src.header.info, ikey)
                    defs.add_info(out_key, number, vtype, desc)
                    defs.note_value("INFO", out_key, ivalue)

        fmt = OrderedDict()
        gt_call = next((c for c in by_mode[core_mode] if c.fmt.get("GT") not in (None, ".", "./.")), None)
        fmt["GT"] = gt_call.fmt["GT"] if gt_call else "0/1"
        fmt["AD"] = fmt_int_list(core["AD"])
        fmt["AF"] = fmt_float(core["VAF"])
        fmt["DP"] = fmt_int(core["DP"])
        fmt["SB"] = fmt_int_list(core["SB"])
        for mode, mode_calls in by_mode.items():
            means = mean_metrics(mode_calls)
            fmt[mode + "_AD"] = fmt_int_list(means["AD"])
            fmt[mode + "_VAF"] = fmt_float(means["VAF"])
            fmt[mode + "_DP"] = fmt_int(means["DP"])
            fmt[mode + "_SB"] = fmt_int_list(means["SB"])
            fmt[mode + "_SOR"] = fmt_float(strand_odds_ratio(means["SB"]), 4) if means["SB"] else "."
        for call in calls:
            src, metrics = call.source, call.metrics
            fmt[src.prefix + "_AD"] = fmt_int_list(metrics["AD"])
            fmt[src.prefix + "_VAF"] = fmt_float(metrics["VAF"])
            fmt[src.prefix + "_DP"] = fmt_int(metrics["DP"])
            fmt[src.prefix + "_SB"] = fmt_int_list(metrics["SB"])
            fmt[src.prefix + "_SOR"] = fmt_float(strand_odds_ratio(metrics["SB"]), 4) if metrics["SB"] else "."
            skip = NATIVE_DUPLICATES.get(src.caller, {"GT"})
            for fkey, fvalue in call.fmt.items():
                if fkey in skip:
                    continue
                out_key = src.prefix + "_" + fkey
                fmt[out_key] = fvalue
                number, vtype, desc = source_definition(src, src.header.format, fkey)
                defs.add_format(out_key, number, vtype, desc)
                defs.note_value("FORMAT", out_key, fvalue)
            add_harmonised_definitions(defs, src.prefix, "[%s %s] " % (src.caller_label, src.mode_label))
        for mode in by_mode:
            add_harmonised_definitions(defs, mode, "[mean of callers, %s] " % mode_labels[mode])
        # Drop per-source and per-mode keys without a value to keep records short.
        fmt = OrderedDict((k, v) for k, v in fmt.items() if v != "." or k in ("GT", "AD", "AF", "DP", "SB"))

        # Veto filters come from knowledge only one caller has, such as Mutect2's
        # germline and panel-of-normals checks. They override a caller majority.
        vetoed = []
        for call in calls:
            for flt in call.filters:
                if flt in veto and flt not in vetoed:
                    vetoed.append(flt)
                    defs.add_filter(flt, "[%s] %s" % (call.source.caller_label, call.source.header.filter.get(flt, "Caller filter")))
        # The required mode, umi2 in the pipeline, is the main evidence. A variant
        # that only the other modes report cannot pass, whatever their votes.
        only = []
        if required_mode is not None and required_mode not in by_mode:
            only = [only_filter_name(list(by_mode), mode_labels)]
            defs.add_filter(only[0], "Reported only in %s mode; PASS needs a call in %s mode"
                            % (" and ".join(mode_labels[m] for m in by_mode), mode_labels[required_mode]))
        if len(passing) >= min_pass and not vetoed and not only:
            filters = ["PASS"]
        elif len(passing) >= min_pass:
            filters = vetoed + only
        else:
            filters = [LOW_SUPPORT_FILTER] + only
            for call in calls:
                for flt in call.filters:
                    if flt != "PASS" and flt not in filters:
                        filters.append(flt)
                        defs.add_filter(flt, "[%s] %s" % (call.source.caller_label, call.source.header.filter.get(flt, "Caller filter")))

        ids = []
        for call in calls:
            for value in call.id.split(";"):
                if value not in (".", "") and value not in ids:
                    ids.append(value)
        merged.append((key, ids, filters, info, fmt))

    return merged, mode_order


def add_harmonised_definitions(defs, prefix, label):
    defs.add_format(prefix + "_AD", "R", "Integer", label + "Ref and alt allele counts")
    defs.add_format(prefix + "_VAF", "A", "Float", label + "Allele fraction, alt / (ref + alt)")
    defs.add_format(prefix + "_DP", "1", "Integer", label + "Read depth reported by the caller")
    defs.add_format(prefix + "_SB", "4", "Integer", label + "Strand counts: ref forward, ref reverse, alt forward, alt reverse")
    defs.add_format(prefix + "_SOR", "1", "Float", label + "Strand odds ratio (GATK formula) from the strand counts")


def write_vcf(path, sample, sources, merged, defs, min_pass, command, required_label=None):
    contig_lines, contig_names = contig_order(sources)
    rank = {name: idx for idx, name in enumerate(contig_names)}
    merged.sort(key=lambda m: (rank.get(m[0][0], len(rank)), m[0][0], m[0][1], m[0][2], m[0][3]))

    pass_rule = "At least %d callers report PASS in at least one UMI mode, and no veto filter applies" % min_pass
    if required_label:
        pass_rule += ", and a caller reported the variant in %s mode" % required_label
    defs.add_filter("PASS", pass_rule)
    defs.add_filter(LOW_SUPPORT_FILTER, "Fewer than %d callers report PASS in any UMI mode" % min_pass)
    fixed_info = [
        ("CALLERS", ".", "String", "Callers that reported the variant in any UMI mode"),
        ("NCALLERS", "1", "Integer", "Number of callers that reported the variant"),
        ("NPASS", "1", "Integer", "Number of callers with FILTER=PASS in at least one UMI mode"),
        ("CALLER_FLAGS", ".", "String", "Filters applied by each caller and UMI mode that did not report PASS, "
                                       "as CALLER_MODE:flag|flag (MT Mutect2, VD VarDict, LF LoFreq; "
                                       "U2 umi2, ST strict)"),
        ("CORE_MODE", "1", "String", "UMI mode whose caller means fill GT:AD:AF:DP:SB"),
        ("MPOS", "1", "Float", "Mean over callers in CORE_MODE of the alt reads' distance from the read end "
                               "(Mutect2 MPOS, a median, and VarDict PMEAN, a mean)"),
    ]
    mode_labels = OrderedDict()
    for source in sources:
        mode_labels.setdefault(source.mode, source.mode_label)
    for mode_label in mode_labels.values():
        fixed_info.append(("CALLERS_" + mode_label.upper(), ".", "String", "Callers that reported the variant in %s mode" % mode_label))
        fixed_info.append(("NPASS_" + mode_label.upper(), "1", "Integer", "Callers with FILTER=PASS in %s mode" % mode_label))
    fixed_format = [
        ("GT", "1", "String", "Genotype from the first caller with one in CORE_MODE (0/1 if none)"),
        ("AD", "R", "Integer", "Mean ref and alt counts across callers in CORE_MODE"),
        ("AF", "A", "Float", "Mean allele fraction, alt / (ref + alt), across callers in CORE_MODE"),
        ("DP", "1", "Integer", "Mean read depth across callers in CORE_MODE"),
        ("SB", "4", "Integer", "Mean strand counts across callers in CORE_MODE: ref fwd, ref rev, alt fwd, alt rev"),
    ]

    with open(path, "w", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=merge_caller_vcfs.py\n")
        out.write("##merge_caller_vcfs_command=%s\n" % command)
        for source in sources:
            out.write("##merge_input=<ID=%s,Caller=%s,Mode=%s,File=%s>\n" % (
                source.prefix, source.caller_label, source.mode_label, source.path.split("/")[-1]))
        seen_meta = set()
        for source in sources:
            for key, value in source.header.other:
                line = "##%s_%s=%s" % (source.prefix, key, value)
                if line not in seen_meta:
                    seen_meta.add(line)
                    out.write(line + "\n")
        alts = []
        for source in sources:
            for line in source.header.alts:
                if line not in alts:
                    alts.append(line)
        for line in alts:
            out.write(line + "\n")
        filter_lines = [l for l in defs.lines() if l.startswith("##FILTER")]
        for line in filter_lines:
            out.write(line + "\n")
        for key, number, vtype, desc in fixed_info:
            out.write('##INFO=<ID=%s,Number=%s,Type=%s,Description="%s">\n' % (key, number, vtype, escape(desc)))
        for line in defs.lines():
            if line.startswith("##INFO"):
                out.write(line + "\n")
        for key, number, vtype, desc in fixed_format:
            out.write('##FORMAT=<ID=%s,Number=%s,Type=%s,Description="%s">\n' % (key, number, vtype, escape(desc)))
        for line in defs.lines():
            if line.startswith("##FORMAT"):
                out.write(line + "\n")
        for line in contig_lines:
            out.write(line + "\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n" % sample)
        for (chrom, pos, ref, alt), ids, filters, info, fmt in merged:
            info_text = ";".join(k if v is True else "%s=%s" % (k, v) for k, v in info.items())
            out.write("\t".join([
                chrom, str(pos), ";".join(ids) if ids else ".", ref, alt, ".",
                ";".join(filters), info_text, ":".join(fmt.keys()), ":".join(fmt.values()),
            ]) + "\n")


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", action="append", required=True, metavar="CALLER:MODE:PATH",
                        help="Normalised VCF of one caller in one UMI mode. Repeat for every input. "
                             "The first mode listed is preferred for the core GT:AD:AF:DP:SB values.")
    parser.add_argument("--sample", required=True, help="Sample name for the output column")
    parser.add_argument("--output", required=True, help="Output VCF (plain text)")
    parser.add_argument("--min-pass-callers", type=int, default=2,
                        help="Callers that must report PASS in some UMI mode for FILTER=PASS [2]")
    parser.add_argument("--veto-filters", default="",
                        help="Comma-separated caller filters that block FILTER=PASS even when enough "
                             "callers pass, for example germline,panel_of_normals [none]")
    parser.add_argument("--required-mode", default=None, metavar="MODE",
                        help="UMI mode in which some caller must report the variant for FILTER=PASS, "
                             "for example umi2. Variants found only in other modes get a filter "
                             "such as StrictOnly [none]")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv if argv is not None else sys.argv[1:])
    sources = []
    for spec in args.input:
        parts = spec.split(":", 2)
        if len(parts) != 3 or not all(parts):
            sys.exit("--input must look like CALLER:MODE:PATH, got: %s" % spec)
        sources.append(Source(parts[0], parts[1], parts[2]))
    prefixes = [s.prefix for s in sources]
    if len(set(prefixes)) != len(prefixes):
        sys.exit("Each CALLER:MODE pair may be given only once: %s" % ", ".join(prefixes))

    warnings = []
    defs = Definitions()
    veto = frozenset(f.strip() for f in args.veto_filters.split(",") if f.strip())
    required, required_label = None, None
    if args.required_mode:
        required, required_label = normalise_mode(args.required_mode)
        if required not in [s.mode for s in sources]:
            sys.exit("--required-mode %s is not one of the input modes: %s"
                     % (args.required_mode, ", ".join(sorted(set(s.mode_label for s in sources)))))
    merged, _ = build(sources, args.sample, args.min_pass_callers, defs, warnings.append, veto, required)
    command = " ".join(["merge_caller_vcfs.py"] + [a.replace("\t", " ") for a in (argv or sys.argv[1:])])
    write_vcf(args.output, args.sample, sources, merged, defs, args.min_pass_callers, command, required_label)

    for message in warnings:
        sys.stderr.write("WARNING: %s\n" % message)
    counts = OrderedDict()
    for _, _, filters, info, _ in merged:
        counts[info["CALLERS"]] = counts.get(info["CALLERS"], 0) + 1
    print("Merged %d variants from %d inputs into %s" % (len(merged), len(sources), args.output))
    print("PASS (>= %d callers): %d" % (args.min_pass_callers, sum(1 for m in merged if m[2] == ["PASS"])))
    if required:
        print("Not reported in %s mode: %d" % (required_label, sum(1 for m in merged if any(f.endswith("Only") for f in m[2]))))
    for callers, count in sorted(counts.items(), key=lambda kv: -kv[1]):
        print("  %-30s %d" % (callers, count))


if __name__ == "__main__":
    main()
