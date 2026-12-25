"""Every committed fixture must be free of the machine, the account and the paths."""

import lzma
import os
import re
import unittest

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")

_FORBIDDEN = {
    "Windows path": re.compile(r"[A-Za-z]:\\[A-Za-z0-9_.]"),
    "Unix home": re.compile(r"/(?:home|Users|mnt|scratch)/"),
    "scratch file": re.compile(r"Gau-[1-9]"),
    "job path echo": re.compile(
        r"^\s*(?:Input=|Output=|Initial command)", re.MULTILINE
    ),
    "timing": re.compile(r"Job cpu time|Elapsed time"),
    "UUID": re.compile(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}"),
    "private address": re.compile(r"\b(?:192\.168|10\.\d+\.\d+)\.\d+\b"),
}
_ARCHIVE = re.compile(r"^ 1[\\|]1[\\|]")


def _samples():
    names = sorted(os.listdir(os.path.join(SAMPLES, "basic")))
    return [f"basic/{name}" for name in names if name.endswith((".log", ".out"))]


def _job_outputs(extension):
    """The outputs in job_outputs, as paths below SAMPLES."""
    names = sorted(os.listdir(os.path.join(SAMPLES, "job_outputs")))
    return [f"job_outputs/{name}" for name in names if name.endswith(extension)]


_SAFE_MOLECULES = {
    "benzene",
    "ethane",
    "h2co",
    "hcn",
    "heptadecane",
    "methyl",
    "n2",
    "o2",
    "tetratriacontane",
    "water",
}


def _checkpoints():
    names = sorted(os.listdir(os.path.join(SAMPLES, "basic")))
    return [f"basic/{name}" for name in names if name.endswith(".fchk")]


def _reference_outputs():
    """Files of the property and grid jobs, as paths below SAMPLES."""
    return [
        f"{folder}/{name}"
        for folder in ("result_tables", "program_grids")
        for name in sorted(os.listdir(os.path.join(SAMPLES, folder)))
    ]


def _read(name):
    path = os.path.join(SAMPLES, name)
    opener = lzma.open if name.endswith(".xz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return handle.read()


class TestFixturePrivacy(unittest.TestCase):
    def test_there_are_fixtures_to_check(self):
        self.assertGreater(len(_samples()), 10)
        self.assertGreater(len(_reference_outputs()), 25)

    def test_no_identifying_text(self):
        for name in _samples() + _job_outputs(".out") + _reference_outputs():
            text = _read(name)
            for label, pattern in _FORBIDDEN.items():
                with self.subTest(fixture=name, kind=label):
                    self.assertIsNone(pattern.search(text))

    def test_checkpoints_hold_no_identifying_text(self):
        self.assertGreater(len(_checkpoints()), 10)
        for name in _checkpoints():
            self.assertIn(os.path.basename(name).split("_")[0], _SAFE_MOLECULES)
        for name in _checkpoints() + _job_outputs(".fchk"):
            text = _read(name)
            for label, pattern in _FORBIDDEN.items():
                with self.subTest(fixture=name, kind=label):
                    self.assertIsNone(pattern.search(text))

    def test_archive_entries_carry_placeholders(self):
        for name in _samples() + _job_outputs(".out") + _reference_outputs():
            lines = _read(name).splitlines()
            for i, line in enumerate(lines):
                if not _ARCHIVE.match(line):
                    continue
                with self.subTest(fixture=name):
                    head = "".join(row[1:] for row in lines[i : i + 3])
                    fields = re.split(r"[\\|]", head)
                    self.assertEqual(fields[2], "HOST")
                    self.assertEqual(fields[7], "USER")
                    self.assertEqual(fields[8], "DATE")


if __name__ == "__main__":
    unittest.main()
