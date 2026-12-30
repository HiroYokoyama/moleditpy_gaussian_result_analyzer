# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is

A MoleditPy plugin that reads Gaussian quantum-chemistry output (`.log`, `.out`)
and formatted checkpoints (`.fchk`, `.fch`) and presents analysis dialogs —
MO visualisation, vibrational modes, NMR,
TD-DFT, charges, forces, trajectories. PySide6 for the UI, pyvista for the 3D
viewer, matplotlib for plots, rdkit for molecule handling.

`gaussian_result_analyzer/` is the whole plugin; there is no `src/` layout. It ships
as a zip of that directory.

## Layout

- `__init__.py` — plugin entry points (`initialize`, `run`) and the
  `PLUGIN_VERSION` constant. Registers windows through the host's context
  registry rather than holding references itself.
- `parser.py` — `GaussianParser` itself: `__init__`, `load_from_memory`, `parse_all`.
  The ~30 `parse_*` methods live in five mixins it inherits —
  `parser_structure.py` (geometry, trajectory, gradients, scans),
  `parser_electronic.py` (MO coefficients, orbital energies, basis, SCF trace),
  `parser_properties.py` (dipole, charges, NBO, energy components) and
  `parser_spectra.py` (NMR, TD-DFT, thermochemistry, frequencies). `parser_results.py`
  has the tables of the property windows (EPR, polarizabilities, solvation,
  counterpoise, vibronic spectra). They all
  fill one `self.data` dict; every dialog reads from that dict. A new Gaussian
  block means a new `parse_*` method in the matching mixin, called from
  `parse_all()`. Ordering there matters — gradients are parsed before the
  trajectory so they can be linked to it. All six modules are listed in
  `tests/test_exception_policy.py`'s `_FULLY_NARROWED`: no broad `except` is
  allowed in any of them.
- `gui.py` — `GaussianResultAnalyzerDialog`, the main window. Owns the file loading,
  the 3D structure, atom picking, and one `show_*` launcher per analysis dialog.
- `fchk.py` — formatted checkpoint sections, structure, basis and orbitals, plus
  properties available without a log. `loading.py` finds matching sibling files, so the one
  Open button serves both kinds. Attachment checks atoms,
  geometry, charge, multiplicity and SCF energy before replacing orbitals.
  `tests/test_fchk.py` compares the paired `*_fk_*.out` / `.fchk` fixtures and
  independently checks orbital orthonormality on a numerical grid.
- One module per analysis type (`freq_analysis.py`, `mo_analysis.py`, …), each a
  self-contained `QDialog`. `NMRDialog` is split the same way `GaussianParser` is:
  `nmr_analysis.py` holds the dialog and its UI, with `nmr_merge.py` (peak
  merging and its persistence; `nmr_equivalence.py`, no Qt, finds the atoms of Auto Merge), `nmr_plot.py` (stick and simulated spectra,
  highlighting, 3D labels) and `nmr_export.py` as mixins. `nmr_multiplets.py`
  (first and second order, drawing of the lines) and `nmr_second_order.py` (kept
  spectra) have no Qt; `tests/test_nmr_multiplets.py` compares them with nmrsim.
- `mo_engine.py` — basis-set evaluation for MO cubes. Read
  `docs/MO_CALCULATION.md` before changing it: a mis-normalized basis function
  still renders as a plausible orbital, so changes there must be verified
  numerically (spherical-harmonic similarity, unit norm, nodal angles) rather
  than by looking at the picture. The same caution applies to the index/spin
  bookkeeping in `mo_analysis.py` — resolving the wrong orbital also produces a
  plausible picture. Keep the explanatory comments in the MO modules; the usual
  minimum-comment rule does not apply there.
- `density_analysis.py` — window of the electron density, spin density and ESP;
  `density.py` and `esp.py` hold the numerics (no Qt), `esp_view.py` the worker and
  drawing. `tests/test_against_cubegen.py` compares them with grids written by the program itself:
  keep it passing without loosening its tolerances.
- `curve_analysis.py` — curve windows (density of states, vibronic spectrum);
  `result_tables.py` — `*_tabs(data)` functions and the table window that shows them.
- `settings.py` — the shared read-merge-atomic-write for the single
  `settings.json` beside the package. Every dialog owns one top-level key, so a
  save must merge rather than replace. Call `load_section(path, key)` /
  `save_section(path, key, values)` and pass the dialog's own `settings_file`;
  the path is deliberately a parameter, because the dialog tests redirect each
  module's `__file__` at a temp dir to keep the suite from writing into the
  package source tree.
- `document.py` — opening another output file starts a new document in MoleditPy:
  unsaved work is offered for saving, the old document is cleared, and undo starts at
  the opened structure. The same file is in the ORCA, Gaussian, GAMESS, Molden, Quantum
  ESPRESSO and VASP analyzers; keep it identical.
- `utils.py` — shared helpers: `save_json_atomic`, `get_default_export_path`,
  and `notify(owner, message, timeout)`. `notify` is the only supported way to
  reach the host's status bar; it walks `self.context` / `parent_dlg` /
  `freq_dialog` / `parent()` itself, logs when there is no host, and survives an
  already-deleted Qt window. Do not call `context.show_status_message` directly.

## Version bumping

`PLUGIN_VERSION` in `gaussian_result_analyzer/__init__.py` is the single source of
truth. The release workflow verifies it matches the pushed tag and fails
otherwise, so bump it in the same commit as the fix it describes.

## Testing

`tests.yml` runs the suite on Python 3.9-3.13 and 3.15, the MoleditPy integration checks and
pylint on every pull request and push to main; `release.yml` publishes a version tag.
Run the affected tests locally and leave the full matrix to CI.

```bash
python run_tests.py                 # whole suite, exactly as CI runs it
python run_tests.py -k parser       # pytest args are forwarded
```

**Always use `run_tests.py`, not `pytest` directly.** It sets
`PYTEST_DISABLE_PLUGIN_AUTOLOAD=1` so local runs match CI, which installs no Qt
binding. An installed `pytest-qt` would otherwise import a real PySide6 during
collection and defeat the stubs the tests rely on — producing failures and
segfaults that do not reproduce in CI.

Coverage (plugin autoload is off, so `-p pytest_cov` is required):

```bash
python run_tests.py -p pytest_cov --cov=gaussian_result_analyzer --cov-report=term-missing
```

Target is above 80%. CI reports it but does not gate on it.

### Python version

CI runs 3.9–3.13 and 3.15. Keep the source 3.9-compatible (`from __future__ import
annotations` where `X | Y` annotations are used); treat CI as authoritative.

## Writing dialog tests

The dialogs need Qt and a live 3D viewer at import time. `tests/gui_harness.py`
provides `load_isolated("module_name")`, which loads one source module against
subclassable Qt stand-ins that keep real state (spin boxes, combos, buttons,
trees, tables, lists remember what you set), then restores the shared
`sys.modules`. `tests/test_nmr_dialog.py` is a representative example.

Traps worth knowing, each of which has cost real debugging time here:

**The widget stubs are permissive.** An unknown attribute returns a MagicMock
instead of raising, so a mistyped method name in a test *passes silently*.
Assert on observable state, not merely that a call happened.

**Settings paths come from the module directory**, sometimes recomputed inside
each method rather than stored on the dialog. Redirect the loaded module's
`__file__` at a temp dir or the suite writes a `settings.json` into the package
source tree (it is gitignored, and was deliberately untracked, so it is easy to
miss):

```python
saved = M.__file__
M.__file__ = os.path.join(self.tmp, "mod.py")
self.addCleanup(lambda: setattr(M, "__file__", saved))
```

**Never install a crippled third-party module into `sys.modules` permanently.**
Several test modules stub `numpy`, `matplotlib` and `PIL`; those stubs must be
*fallbacks used only when the real package is absent*. A stub that overwrites a
working package breaks every later test doing real numerics — matplotlib
resolves `numpy` and its Agg backend from `sys.modules` at call time, long after
import.

**Qt idioms that hang against a MagicMock.** `while layout.count(): takeAt(0)`
and `while it.value(): ...; it += 1` never terminate when the counter is a
MagicMock. The harness provides stateful layouts and a terminating tree iterator
for this reason; if you add a stub, make sure loop conditions can go falsy.

**Patch where the name is bound.** Some methods import Qt lazily inside the
function body (`from PySide6.QtWidgets import QInputDialog`) — wrap those calls in
`gui_harness.qt_available(QInputDialog=fake)`. Others import at module level —
patch the loaded module's attribute (`patch.object(M, "QInputDialog", fake)`).
Sibling dialogs imported lazily (`from .bond_analysis import ...`) are patched
through `sys.modules[f"{G.__package__}.bond_analysis"]`.

**Avoid patching `builtins.open`** — it breaks pytest's own I/O and hangs the
run. Point at a genuinely unwritable path instead (e.g. a path under a file).

**Keep exporter tests off the rasteriser.** Assert that `savefig` was driven
rather than writing real bytes; a real render pulls in Agg and Pillow, which
other test modules stub out.

## Fixture shapes

Match what `parser.py` actually produces, or tests pass against fiction:

- MO dicts are keyed `"0_alpha"` but carry a numeric `"id"`, both from 0. What the
  user sees (tree rows, cube names `<job>_MO_<id+1>.cube`, TD-DFT transitions) is
  Gaussian's number, `id + 1`.
- Convergence entries store the raw Gaussian verdict string (`"YES"`/`"NO"`), not a
  bool.
- Convergence entries are keyed by Gaussian's row names (`"Maximum Force"`,
  `"RMS Displacement"`, …), and each `scan_steps` entry holds the table printed
  after its own `Step number` line, not the previous step's.
- `spin_s2` is a dict (`actual`/`ideal`/`contamination`), not a float.
- NBO hybrids are dicts with `atom_sym`, `atom_idx`, `s_pct`, `p_pct`, `d_pct`,
  `label`.
- FMO rows label atoms with a single `"0-C"` token.
- A scan over several coordinates gives each step `scan_coord2`, `scan_coord3`, ...
  and `scan_labels`.
- `ir`, `raman` and the depolarization ratios are None where Gaussian prints asterisks.
- `parser.data` starts as the whole file (last value of each kind). A file with several
  calculations fills `parser.views` with (label, data) for the whole file and each of
  them; the main window's job selector swaps `parser.data`, so never keep a reference.
- A checkpoint with natural or natural transition orbitals beside an output with its own
  MOs is `parser.checkpoint_view`, the last entry of `parser.views`. NTOs carry
  `nto_weight` and no energy. Only the route or a heading decides this, never the values.

## Features follow the program

A control exists only for what Gaussian prints: no Mayer, NEB or per-mode dipole
derivative controls. `tests/claimed_features.py` is the list of claims, each with a
real job; add to it with any new feature, and run `tests/test_real_windows.py`, which
presses every button under real Qt.

## Sample outputs

Files in `tests/sample_outputs/` must go through `tools/sanitize_gaussian_log.py`
and contain only textbook molecules. Never commit a raw log: it records the path,
user and machine.

`tests/sample_outputs/job_outputs/` holds every output of the reference jobs, failed
runs included, sanitized with `tools/sanitize_gaussian_log.py`. `tests/test_job_outputs.py`
checks each against its own text and against `expected.json`, a digest of all parsed
values. After an intended parser change run `python tests/test_job_outputs.py --update`
and review which keys of `expected.json` moved.

## Conventions

Error handling policy is in `CONTRIBUTING.md` and is enforced in review: never
hide errors, never crash. UI slots and callbacks catch, log, and tell the user;
internal helpers propagate. Empty `except` blocks are not acceptable.

Two tests enforce that mechanically rather than leaving it to review:

- `tests/test_exception_policy.py` — a broad `except Exception` is allowed only
  where it is justified, and the five parser modules permit none at all. The
  count is a ratchet: it may fall freely, and raising it has to change that file.
- `tests/test_log_messages.py` — a caught exception must be logged with the
  operation that failed. **Never write `logging.warning("silenced: %s", e)`** or
  any placeholder like it; there were 135 of these and they made every log
  unactionable, since a user reporting "nothing happened" produced a line that
  named neither the operation nor the object. Say what was being attempted and
  interpolate the identifying detail: `logging.warning("NMR: reading merged
  peaks from %s failed: %s", path, e)`. No f-strings in logging calls.

Comments are minimal — one short line only where the logic is genuinely
non-obvious, with the failure scenario in the commit message rather than the
code. Docstrings are the exception to that and are expected: one line, saying
what the function does, never restating the signature. The MO modules
(`mo_analysis.py`, `mo_engine.py`, `mo_compare.py`) are exempt from the
minimum-comment rule entirely — see the note in Layout.

`pylint` is a score ratchet at `--fail-under=9.0`, so the score may rise but
not fall. Treat its
advice as advice: its `unnecessary-lambda` reports are wrong here, because
`connect(lambda: self.method())` deliberately stops Qt feeding a signal's
argument into a method's first parameter.

## Copied maintenance scripts

See [scripts/COMMON_TOOLS.md](scripts/COMMON_TOOLS.md) for canonical ownership, pinned versions and update instructions. Common script unit tests stay in the canonical repository; retain this repository's own integration checks.
