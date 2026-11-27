"""The --help text of main.nf lists every parameter defined in nextflow.config."""
import os
import re
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def config_params():
    """Names assigned at the top level of the params { } block."""
    with open(os.path.join(ROOT, "nextflow.config"), encoding="utf-8") as handle:
        text = handle.read()
    start = text.index("params {")
    depth = 0
    for pos in range(start, len(text)):
        if text[pos] == "{":
            depth += 1
        elif text[pos] == "}":
            depth -= 1
            if depth == 0:
                break
    block = text[start + len("params {"):pos]
    return set(re.findall(r"^  ([a-z][a-z0-9_]*)\s*=", block, re.M))


def help_text():
    with open(os.path.join(ROOT, "main.nf"), encoding="utf-8") as handle:
        text = handle.read()
    return text[text.index("def helpMessage()"):text.index("def validate_params()")]


class HelpListsEveryParam(unittest.TestCase):
    def test_config_params_found(self):
        self.assertIn("consensus", config_params())
        self.assertIn("skip_manta", config_params())

    def test_every_param_in_help(self):
        listed = set(re.findall(r"--([a-z][a-z0-9_]*)", help_text()))
        self.assertEqual(sorted(config_params() - listed), [])


if __name__ == "__main__":
    unittest.main()
