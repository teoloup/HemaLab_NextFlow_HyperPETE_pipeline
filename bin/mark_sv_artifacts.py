#!/usr/bin/env python3
"""Mark structural variants that recur across a batch of Manta VCFs.

Systematic errors, such as mapping artifacts in GC-rich or repetitive exons,
show up in many samples at the same breakpoints. For every SV record this
script counts the VCFs of the batch that hold a similar SV, and marks the
record when that count reaches the batch threshold, like the Mark_artifacts
script does for small variants.

Two SV records are similar when they share SVTYPE and chromosome and each
breakpoint lies within --window bp of the other, after widening it by the
confidence interval Manta reports (CIPOS, CIEND). Breakends (BND) must also
join the same mate chromosome with the same orientation. Insertions of known
length must differ by at most --window bp or 20% of the longer insertion.

Every record gets INFO/SVBatchCount. Marked records also get
INFO/MarkedArtifact and INFO/ArtifactFreqInBatch, the tags the small-variant
marker writes. A record is marked when its count is at least
ceil(batch size x --threshold) and at least 2, so a one-sample batch marks
nothing. Records are counted whatever their FILTER, as recurring errors may
pass in some samples and fail in others.

Only the Python standard library is used.
"""

import argparse
import bisect
import gzip
import math
import os
import re
import sys
from collections import defaultdict

BND_ALT = re.compile(r"^([^\[\]]*)([\[\]])([^\[\]:]+):(\d+)([\[\]])([^\[\]]*)$")
INS_LENGTH_TOLERANCE = 0.2
MIN_MARK_COUNT = 2
OWN_INFO_KEYS = ("SVBatchCount", "MarkedArtifact", "ArtifactFreqInBatch")


class SvRecord(object):
    """The parts of one VCF record needed to compare SVs."""

    __slots__ = ("file_index", "cols", "svtype", "chrom", "ci", "mate_chrom",
                 "mate_pos", "mate_ci", "orientation", "end", "end_ci", "length")

    def __init__(self, file_index, cols):
        self.file_index = file_index
        self.cols = cols
        self.chrom = cols[0]
        self.svtype = None
        self.ci = None
        self.mate_chrom = None
        self.mate_pos = None
        self.mate_ci = None
        self.orientation = None
        self.end = None
        self.end_ci = None
        self.length = None


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_info(text):
    info = {}
    if text in (".", ""):
        return info
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        elif item:
            info[item] = True
    return info


def text_value(info, key):
    value = info.get(key)
    return value if isinstance(value, str) else None


def interval(pos, ci_text):
    """A breakpoint position widened by a CIPOS or CIEND confidence interval."""
    if ci_text:
        parts = ci_text.split(",")
        if len(parts) >= 2:
            try:
                return pos + int(parts[0]), pos + int(parts[1])
            except ValueError:
                pass
    return pos, pos


def gap(a, b):
    """Distance in bp between two intervals, 0 when they overlap."""
    return max(0, b[0] - a[1], a[0] - b[1])


def first_length(value):
    if not value:
        return None
    try:
        return abs(int(value.split(",")[0])) or None
    except ValueError:
        return None


def read_vcf(path):
    header, records = [], []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                header.append(line)
            else:
                records.append(line.split("\t"))
    return header, records


def describe(file_index, records):
    """SvRecord objects for the records of one VCF. BND mates are found by ID."""
    ci_by_id = {}
    parsed = []
    for cols in records:
        info = parse_info(cols[7])
        pos = int(cols[1])
        ci = interval(pos, text_value(info, "CIPOS"))
        if cols[2] != ".":
            ci_by_id[cols[2]] = (pos, ci)
        parsed.append((cols, info, pos, ci))

    svs = []
    for cols, info, pos, ci in parsed:
        sv = SvRecord(file_index, cols)
        sv.svtype = text_value(info, "SVTYPE")
        sv.ci = ci
        if sv.svtype == "BND":
            match = BND_ALT.match(cols[4])
            if match:
                sv.mate_chrom = match.group(3)
                sv.mate_pos = int(match.group(4))
                mate = ci_by_id.get(text_value(info, "MATEID") or "")
                if mate is not None and mate[0] == sv.mate_pos:
                    sv.mate_ci = mate[1]
                else:
                    sv.mate_ci = (sv.mate_pos, sv.mate_pos)
                # Bracket direction and whether the local sequence comes first
                # (t[p[ or t]p]) or last ([p[t or ]p]t) fix the orientation.
                sv.orientation = (match.group(2), bool(match.group(1)))
        elif sv.svtype:
            end_text = text_value(info, "END")
            sv.end = int(end_text) if end_text else pos
            sv.end_ci = interval(sv.end, text_value(info, "CIEND"))
            if sv.svtype == "INS":
                sv.length = first_length(text_value(info, "SVLEN")) or first_length(text_value(info, "SVINSLEN"))
                if sv.length is None and not cols[4].startswith("<"):
                    sv.length = abs(len(cols[4]) - len(cols[3])) or None
        svs.append(sv)
    return svs


def similar(a, b, window):
    if a.svtype is None or a.svtype != b.svtype or a.chrom != b.chrom:
        return False
    if gap(a.ci, b.ci) > window:
        return False
    if a.svtype == "BND":
        return (a.mate_chrom is not None and a.mate_chrom == b.mate_chrom
                and a.orientation == b.orientation
                and gap(a.mate_ci, b.mate_ci) <= window)
    if gap(a.end_ci, b.end_ci) > window:
        return False
    if a.svtype == "INS" and a.length and b.length:
        tolerance = max(window, INS_LENGTH_TOLERANCE * max(a.length, b.length))
        return abs(a.length - b.length) <= tolerance
    return True


def batch_counts(svs, window):
    """Map id(sv) to the number of input VCFs that hold an SV similar to it."""
    buckets = defaultdict(list)
    for sv in svs:
        if sv.svtype:
            buckets[(sv.chrom, sv.svtype)].append(sv)
    counts = {}
    for bucket in buckets.values():
        bucket.sort(key=lambda sv: sv.ci[0])
        starts = [sv.ci[0] for sv in bucket]
        widest = max(sv.ci[1] - sv.ci[0] for sv in bucket)
        for sv in bucket:
            lo = bisect.bisect_left(starts, sv.ci[0] - window - widest)
            hi = bisect.bisect_right(starts, sv.ci[1] + window)
            files = set(other.file_index for other in bucket[lo:hi] if similar(sv, other, window))
            counts[id(sv)] = len(files)
    return counts


def min_mark_count(n_files, threshold):
    # Rounding first keeps, for example, 10 x 0.3 at 3 instead of 3.0000000000000004.
    return max(MIN_MARK_COUNT, int(math.ceil(round(n_files * threshold, 9))))


def output_name(path):
    name = os.path.basename(path)
    for suffix in (".vcf.gz", ".vcf"):
        if name.endswith(suffix):
            name = name[:-len(suffix)]
            break
    return name + "_artifacts_marked.vcf"


def partner(sv):
    if sv.svtype == "BND" and sv.mate_chrom is not None:
        return "%s:%d" % (sv.mate_chrom, sv.mate_pos)
    if sv.end is not None:
        return "END=%d" % sv.end
    return "."


def marked_header(header, n_files, threshold, min_count, window):
    own = tuple("##INFO=<ID=%s," % key for key in OWN_INFO_KEYS)
    lines = [line for line in header
             if not line.startswith(own) and not line.startswith("##mark_sv_artifacts=")]
    new_lines = [
        '##INFO=<ID=SVBatchCount,Number=1,Type=Integer,Description="Number of VCFs in this batch, '
        'this one included, with a similar SV: same SVTYPE and orientation, breakpoints within '
        'CIPOS/CIEND plus %d bp">' % window,
        '##INFO=<ID=MarkedArtifact,Number=0,Type=Flag,Description="SV marked as a recurrent '
        'putative artifact in this batch">',
        '##INFO=<ID=ArtifactFreqInBatch,Number=1,Type=Float,Description="Fraction of input VCF '
        'files containing a similar SV">',
        "##mark_sv_artifacts=<BatchSize=%d,Threshold=%s,MinCount=%d,Window=%d>"
        % (n_files, threshold, min_count, window),
    ]
    return lines[:-1] + new_lines + lines[-1:]


def marked_info(info_text, count, n_files, mark):
    items = [] if info_text in (".", "") else [
        item for item in info_text.split(";") if item.split("=", 1)[0] not in OWN_INFO_KEYS]
    items.append("SVBatchCount=%d" % count)
    if mark:
        items.append("MarkedArtifact")
        items.append("ArtifactFreqInBatch=%s" % round(count / float(n_files), 6))
    return ";".join(items)


def mark_batch(paths, threshold, window, outdir, counts_path):
    if not paths:
        raise SystemExit("No VCF files given")
    names = [output_name(path) for path in paths]
    if len(set(names)) != len(names):
        raise SystemExit("Input VCFs must have distinct file names")
    vcfs = [read_vcf(path) for path in paths]
    svs_per_file = [describe(index, records) for index, (_, records) in enumerate(vcfs)]
    all_svs = [sv for svs in svs_per_file for sv in svs]
    counts = batch_counts(all_svs, window)
    n_files = len(paths)
    min_count = min_mark_count(n_files, threshold)
    print("VCFs in batch: %d" % n_files)
    print("An SV is marked when a similar SV is in at least %d VCFs (window %d bp)" % (min_count, window))

    os.makedirs(outdir, exist_ok=True)
    recurrent = []
    for path, name, (header, _), svs in zip(paths, names, vcfs, svs_per_file):
        n_marked = 0
        out_path = os.path.join(outdir, name)
        with open(out_path, "w") as out:
            for line in marked_header(header, n_files, threshold, min_count, window):
                out.write(line + "\n")
            for sv in svs:
                count = counts.get(id(sv), 1)
                mark = count >= min_count
                n_marked += mark
                cols = list(sv.cols)
                cols[7] = marked_info(cols[7], count, n_files, mark)
                out.write("\t".join(cols) + "\n")
                if count >= 2:
                    recurrent.append((count, os.path.basename(path), sv, mark))
        print("%s: %d SV records, %d marked -> %s" % (os.path.basename(path), len(svs), n_marked, out_path))

    recurrent.sort(key=lambda row: (-row[0], row[2].chrom, int(row[2].cols[1]), row[1]))
    with open(counts_path, "w") as out:
        out.write("# SV records found in at least 2 of %d VCFs; marked when found in at least %d\n"
                  % (n_files, min_count))
        out.write("vcf\tchrom\tpos\tid\tsvtype\tpartner\tfilter\tbatch_count\tbatch_freq\tmarked\n")
        for count, vcf_name, sv, mark in recurrent:
            out.write("\t".join([
                vcf_name, sv.chrom, sv.cols[1], sv.cols[2], sv.svtype or ".", partner(sv),
                sv.cols[6], str(count), str(round(count / float(n_files), 6)), "yes" if mark else "no",
            ]) + "\n")
    print("Recurrent SV records: %d -> %s" % (len(recurrent), counts_path))


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Mark SVs that recur across a batch of Manta VCFs (one VCF per sample).")
    parser.add_argument("-v", "--vcf_files", nargs="+", help="VCF files of the batch, space separated (or use -l)")
    parser.add_argument("-l", "--list", help="File with one VCF path per line (or use -v)")
    parser.add_argument("-t", "--threshold", type=float, default=0.5,
                        help="Fraction of the batch (0-1) a similar SV must reach to be marked [0.5]")
    parser.add_argument("-w", "--window", type=int, default=10,
                        help="Extra distance in bp allowed between breakpoints beyond CIPOS/CIEND [10]")
    parser.add_argument("-r", "--outdir", default=".", help="Folder for the marked VCFs [.]")
    parser.add_argument("--counts", help="TSV of recurrent SV records [OUTDIR/sv_batch_counts.tsv]")
    args = parser.parse_args(argv)

    paths = list(args.vcf_files or [])
    if args.list:
        with open(args.list) as handle:
            paths.extend(line.strip() for line in handle if line.strip())
    if not paths:
        parser.error("Give VCF files with -v or a list file with -l")
    if not 0 <= args.threshold <= 1:
        parser.error("--threshold must be between 0 and 1")
    if args.window < 0:
        parser.error("--window must not be negative")
    counts_path = args.counts or os.path.join(args.outdir, "sv_batch_counts.tsv")
    mark_batch(paths, args.threshold, args.window, args.outdir, counts_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
