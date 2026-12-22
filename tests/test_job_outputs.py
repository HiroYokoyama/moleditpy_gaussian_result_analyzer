"""Every output of the reference jobs, parsed whole.

The jobs in sample_outputs/job_outputs were run for this suite, failed ones
included. Two checks cover each: the main results are read a second time straight
from the text, and a digest of everything the parser returns is compared with
expected.json, so a change in any value shows up.

After an intended change, rewrite the digests and review the diff:
    python tests/test_job_outputs.py --update
"""

import json
import math
import os
import re
import sys
import unittest
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "job_outputs")
EXPECTED = os.path.join(FOLDER, "expected.json")
_NUMBER = r"-?\d+\.\d+"
_PARSED = {}
#: The energy shown is not the last SCF one; the digests cover these.
_SEVERAL_ENERGIES = {
    "ch2_casscf_opt.out",
    "ethanol_oniom_td.out",
    "water_cbsqb3.out",
    "water_g4.out",
}
#: Jobs that stopped before Gaussian stored a molecule.
_EMPTY_CHECKPOINTS = {"ethanol_oniom_embed.fchk", "h2co_ccsdt_opt.fchk"}
#: A rigid scan's checkpoint does not say which point its energy belongs to.
_RIGID_SCANS = {
    "water_mp2_rigidscan.fchk",
    "water_mp4_rigid2d.fchk",
    "water_qcisdt_rigid.fchk",
}


def _checkpoints():
    return [n for n in _names(".fchk") if n not in _EMPTY_CHECKPOINTS]


def _names(extension=".out"):
    return sorted(f for f in os.listdir(FOLDER) if f.endswith(extension))


def _text(name):
    with open(os.path.join(FOLDER, name), encoding="utf-8") as handle:
        return handle.read()


def _data(name):
    """The parser's result for *name*, parsed once per run."""
    if name not in _PARSED:
        parser = _parser_class()()
        load = parser.load_fchk if name.endswith(".fchk") else parser.load_from_memory
        load(_text(name), name)
        _PARSED[name] = parser.data
    return _PARSED[name]


def _parser_class():
    if "class" not in _PARSED:
        _PARSED["class"] = load_standalone_parser("job_outputs").GaussianParser
    return _PARSED["class"]


def _last(pattern, text):
    """The last match of *pattern* in *text*, or None."""
    match = None
    for match in re.finditer(pattern, text, re.MULTILINE):
        pass
    return match


def _last_float(pattern, text):
    match = _last(pattern, text)
    return float(match.group(1)) if match else None


def _leaves(value):
    """Every number and text inside nested *value*, in a fixed order."""
    if isinstance(value, dict):
        for key in sorted(value, key=str):
            yield str(key)
            yield from _leaves(value[key])
    elif isinstance(value, (list, tuple)):
        for item in value:
            yield from _leaves(item)
    else:
        yield value


def _digest(value):
    """*value* itself when it is a scalar, else its size, sums and text checksum."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    total = size = 0.0
    words = []
    for leaf in _leaves(value):
        number = isinstance(leaf, (int, float)) and not isinstance(leaf, bool)
        if number and math.isfinite(leaf):
            total += leaf
            size += abs(leaf)
        else:
            words.append(str(leaf))
    return {
        "entries": len(value),
        "sum": round(total, 6),
        "abs_sum": round(size, 6),
        "text": zlib.crc32("\n".join(words).encode("utf-8")),
    }


def _digests(name):
    return {
        k: _digest(v) for k, v in _data(name).items() if v not in (None, [], {}, "")
    }


def _same(got, want):
    """Equal, allowing floating-point noise between platforms."""
    if isinstance(got, dict) and isinstance(want, dict):
        return got.keys() == want.keys() and all(_same(got[k], want[k]) for k in got)
    if isinstance(got, float) or isinstance(want, float):
        if not isinstance(got, (int, float)) or not isinstance(want, (int, float)):
            return False
        return math.isclose(got, want, rel_tol=1e-9, abs_tol=2e-6)
    return got == want


class TestDigests(unittest.TestCase):
    def test_nothing_the_parser_returns_has_changed(self):
        with open(EXPECTED, encoding="utf-8") as handle:
            expected = json.load(handle)
        self.assertEqual(sorted(expected), sorted(_names() + _checkpoints()))
        for name, want in expected.items():
            got = _digests(name)
            changed = [
                f"{key}: {want.get(key)} -> {got.get(key)}"
                for key in sorted(got.keys() | want.keys())
                if not _same(got.get(key), want.get(key))
            ]
            with self.subTest(output=name):
                self.assertEqual(changed, [])


class TestAgainstTheText(unittest.TestCase):
    """The main results, read a second time without the parser."""

    def _assert_close(self, got, want, delta):
        self.assertEqual(got is None, want is None, (got, want))
        if want is not None:
            self.assertAlmostEqual(got, want, delta=delta)

    def test_charges_add_up_to_the_molecular_charge(self):
        for name in _names():
            with self.subTest(output=name):
                data = _data(name)
                for scheme, rows in (data.get("charges") or {}).items():
                    self.assertEqual(len(rows), len(data["atoms"]), scheme)
                    total = sum(row["charge"] for row in rows)
                    self.assertAlmostEqual(
                        total, data["charge"], delta=0.02, msg=scheme
                    )

    def test_termination(self):
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                ended = (
                    _last(r"^ (Normal|Error) termination", text).group(1) == "Normal"
                )
                self.assertEqual(
                    data["termination_status"] == "Terminated normally", ended
                )

    def test_energy(self):
        """The last SCF energy, or the last extrapolated one of an ONIOM job."""
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                if name in _SEVERAL_ENERGIES:
                    continue
                oniom = "ONIOM: extrapolated energy" in text
                label = "ONIOM: extrapolated energy" if oniom else "SCF Done:.*?"
                want = _last_float(rf"^ {label} =\s+({_NUMBER}(?:[DE][+-]\d+)?)", text)
                self._assert_close(data["scf_energy"], want, 1e-6)

    def test_free_energy(self):
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                want = _last_float(
                    rf"Sum of electronic and thermal Free Energies=\s+({_NUMBER})", text
                )
                self._assert_close((data.get("thermal") or {}).get("gibbs"), want, 1e-6)

    def test_frequencies(self):
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                start = text.rfind("Harmonic frequencies (cm**-1)")
                rows = re.findall(r"^ Frequencies --(.*)$", text[start:], re.MULTILINE)
                want = (
                    [float(x) for row in rows for x in row.split()]
                    if start >= 0
                    else []
                )
                got = [mode["freq"] for mode in data.get("frequencies") or []]
                self.assertEqual(
                    [round(x, 2) for x in got], [round(x, 2) for x in want]
                )

    def test_charge_and_multiplicity(self):
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                match = _last(r"Charge =\s*(-?\d+) Multiplicity = (\d+)", text)
                if match:
                    want = (int(match.group(1)), int(match.group(2)))
                    self.assertEqual((data["charge"], data["mult"]), want)


class TestCheckpoints(unittest.TestCase):
    """Each log's formatted checkpoint tells the same as the log."""

    def test_a_job_that_never_started_is_refused(self):
        for name in sorted(_EMPTY_CHECKPOINTS):
            with self.subTest(output=name):
                parser = _parser_class()()
                with self.assertRaisesRegex(ValueError, "no molecular structure"):
                    parser.load_fchk(_text(name), name)

    def test_structure_and_energy_match_the_log(self):
        for name in _checkpoints():
            with self.subTest(output=name):
                fchk, log = _data(name), _data(name[:-5] + ".out")
                self.assertEqual(fchk["atoms"], log["atoms"])
                self.assertEqual(
                    (fchk["charge"], fchk["mult"]), (log["charge"], log["mult"])
                )
                if name in _RIGID_SCANS:
                    self.assertIsNone(fchk["scf_energy"])
                else:
                    self.assertAlmostEqual(
                        fchk["scf_energy"], log["scf_energy"], delta=1e-5
                    )


def _update():
    """Write expected.json from what the parser returns now."""
    digests = {name: _digests(name) for name in sorted(_names() + _checkpoints())}
    with open(EXPECTED, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(digests, handle, indent=1, sort_keys=True)
        handle.write("\n")


if __name__ == "__main__":
    if "--update" in sys.argv:
        _update()
    else:
        unittest.main()
