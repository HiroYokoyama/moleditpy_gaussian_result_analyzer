# How Molecular Orbitals Are Evaluated

Reference for `gaussian_result_analyzer/mo_engine.py`, which evaluates molecular orbitals parsed from Gaussian `.fchk` checkpoints or `.log` outputs on a 3-D grid and writes Gaussian `.cube` files.

The goal is that anyone changing the MO engine or parser can verify correctness numerically against independent references rather than by eye — see [Verification and reference agreement](#5-verification-and-reference-agreement-s-through-i).

## 1. Overview and supported shells

A molecular orbital is evaluated as a linear combination of atom-centred contracted Gaussian basis functions:

```
psi_i(r) = sum_mu  C[mu][i] * phi_mu(r)
```

- **From `.fchk` (`fchk.py`)**: shell types, exponents, contraction coefficients (including `SP` shells), coordinates (in Bohr), and 12-digit MO coefficients come directly from the formatted checkpoint.
- **From `.log` alone (`parser_electronic.py`)**: `C` comes from Gaussian's `Molecular Orbital Coefficients` table (`Pop=Full`), and `phi_mu` comes from the `GFInput` basis-set block (`IOp(6/7=3)`).

`BasisSetEngine.evaluate_mo_on_grid` evaluates `psi_i(r)` over the 3-D grid.

### Supported shell types (`S` through `I`)

`_precompute_shells` folds contraction coefficients, primitive normalizations, and angular weights into one coefficient array per component. Components per shell, in Gaussian's order:

| `type` | Shell | Count | Order |
|---|---|---|---|
| 0 | S | 1 | — |
| 1 | P | 3 | `px, py, pz` |
| 2 | D (Cartesian, `6D`) | 6 | `xx, yy, zz, xy, xz, yz` |
| 2 | D (spherical, `5D`) | 5 | `m = 0, +1, −1, +2, −2` |
| 3 | F (Cartesian, `10F`) | 10 | `xxx, yyy, zzz, xyy, xxy, xxz, xzz, yzz, yyz, xyz` |
| 3 | F (spherical, `7F`) | 7 | `m = 0, +1, −1, +2, −2, +3, −3` |
| 4 | G (Cartesian, `15G`) | 15 | `zzzz, yzzz, …, xxxx` (Gaussian lexicographic order) |
| 4 | G (spherical, `9G`) | 9 | `m = 0, +1, −1, …, +4, −4` |
| 5 | H (Cartesian, `21H`) | 21 | `zzzzz, yzzzz, …, xxxxx` |
| 5 | H (spherical, `11H`) | 11 | `m = 0, +1, −1, …, +5, −5` |
| 6 | I (Cartesian, `28I`) | 28 | `zzzzzz, yzzzzz, …, xxxxxx` |
| 6 | I (spherical, `13I`) | 13 | `m = 0, +1, −1, …, +6, −6` |

`SP` shells are split into one `S` shell and one `P` shell. Each Cartesian function is unit-normalized on its own (`xx` and `xy` both have norm 1, matching Gaussian's "Overlap normalization").

### Refusing unsupported basis sets

Shells beyond `I` (`K` and higher, `l >= 7`) are not supported:

- `_precompute_shells` raises `UnsupportedBasisError` instead of skipping the shell (skipping leaves `start_idx` misaligned and silently shifts every subsequent MO coefficient).
- `mo_analysis` also checks `len(coeffs) == engine.n_basis` and refuses mismatches with an explicit dialog instead of silently truncating the vector.

## 2. Mathematical formulation

### Cartesian Gaussian primitives

A primitive of angular momentum `(l, m, n)` with `L = l + m + n` is

```
g(r) = N(alpha, l, m, n) * x^l y^m z^n * exp(-alpha * r^2)
```

`_normalization_prefactor` computes `N` so that `integral |g|^2 dV = 1`:

```
N = (2*alpha/pi)^(3/4) * sqrt( (8*alpha)^L * l! m! n! / ((2l)! (2m)! (2n)!) )
```

equivalent to `(2*alpha/pi)^(3/4) * (4*alpha)^(L/2) / sqrt((2l-1)!! (2m-1)!! (2n-1)!!)`. Crucially, `N` depends on how `L` is split across axes — for example `N(0,0,3) / N(2,0,1) = 1 / sqrt(5)`.

### Spherical solid harmonics (`_build_sph_defs`)

Real solid harmonics `r^l Y_lm` (without Condon–Shortley phase) are specified as polynomials in raw Cartesian monomials — e.g., `f(z^3) ~ 2z^3 - 3x^2 z - 3y^2 z`. Because the engine evaluates **normalized** Cartesian primitives `N(l,m,n) * x^l y^m z^n`, `_build_sph_defs` performs two steps for every `f`, `g`, `h`, and `i` component:

1. **Shape**: divide each raw monomial coefficient by `N_cart_part(l, m, n)` to recover the exact solid harmonic polynomial.
2. **Scale**: normalize the linear combination to `<phi|phi> = 1` using the closed-form intra-shell overlap in `_angular_overlap`:

```
S(a, b) = 2^L * (A-1)!! (B-1)!! (C-1)!! * N_cart_part(a) * N_cart_part(b)
```

where `A = a_x + b_x` (zero if any of `A, B, C` is odd). Only the integer polynomials are hand-written; all normalization constants are derived. The `d` table uses exact constants (`np.sqrt(3) / 2` for `d(x^2-y^2)`).

## 3. Gaussian-specific conventions

- **Mixed spherical/Cartesian detection**: A job can mix Cartesian and spherical shells (e.g. `5D 10F` or `6D 7F`). In `.fchk`, negative shell types encode spherical (`-2` = `5D`, `-3` = `7F`, …) and positive types encode Cartesian. In `.log`-only parsing, `_note_cartesian` inspects the MO table's AO labels and sets `cartesian_d` through `cartesian_i` independently per angular momentum.
- **Cartesian ordering for `L >= 4`**: Unlike Gaussian's hand-ordered `6D` and `10F` tables, Cartesian `g` (`15G`), `h` (`21H`), and `i` (`28I`) follow lexicographic order from `Z^L` down to `X^L`: `[(lx, ly, L - lx - ly) for lx in range(L + 1) for ly in range(L - lx + 1)]`.
- **1-based orbital numbering**: Internally an MO dict uses 0-based `id` and key `"<id>_<spin>"`. Everything user-facing — MO tree, CSV export, Compare MOs, energy diagram, TD-DFT transitions (`8 -> 9`), and cube filenames (`<job>_MO_<n>.cube`, `_a`/`_b` for UHF) — uses Gaussian's 1-based numbering (`id + 1` via `utils.mo_number`).
- **Cached cube safety**: Before reusing a cached cube, `utils.cube_holds_other_orbital` checks its comment line so cubes written by pre-1.8.1 versions (0-based filenames) are regenerated in place instead of loading the wrong orbital.
- **Partial MO tables and overflowed energies**: `Pop=Regular` prints only 5 occupied + 5 virtual orbitals, so the energy diagram keys lookups by orbital `id` rather than list position. Core energies below `-999.99999 Eh` print as `*****` in logs and are stored as `0` so later orbitals keep their numbers.

## 4. Grid and cube output

- `CalcWorker` builds a padded bounding box around the molecule, evaluates the MO on it, and writes a Gaussian `.cube` file in **Bohr** (Z-fastest / C order; `vis._build_grid` reshapes to X-fastest / F order for PyVista `StructuredGrid`).
- Every Bohr ↔ Angstrom conversion across `fchk.py`, `mo_engine.py`, `mo_analysis.get_engine`, and `vis.py` uses one constant: `utils.BOHR_TO_ANGSTROM = 0.529177249`.
- A negative voxel count on the `NX` line indicates Angstrom grid spacing; `vis._build_grid` honours that flag rather than converting unconditionally.

## 5. Verification and reference agreement (`s` through `i`)

Changes to basis functions must be verified numerically, never by eye:

1. **Angular shape (`tests/test_mo_engine.py`)**: Every spherical component (`d` through `i`) is compared against `scipy.special.sph_harm_y` on random unit vectors (cosine similarity = `1.000000`).
2. **Exact normalization (`tests/test_mo_engine.py`, `tests/test_bugfix_gaussian_mo.py`)**: Quadrature check plus closed-form `_angular_overlap` check to `1e-12`, and positive-sign check against standard real solid harmonics in Gaussian order (`0, +1, −1, …`).
3. **Closed-form nodal cones (`tests/test_mo_engine.py`)**: `f(z^3)` at `39.23°` (`5 cos^2 theta = 3`) and `g(z^4)` at `30.56°` and `70.12°` (`cos^2 theta = (3 ± 2 sqrt(6/5)) / 7`).
4. **Analytic `C^T S C = I` and `cubegen` grid comparison (`tests/test_mo_reference_gaussian*.py`)**: Direct comparison against Gaussian 16 `cubegen` (80³ grids, fixed phase, no sign flip):

| Job | Basis / shells | Tested MOs (incl. high-`l` virtuals) | rel. L2 vs `cubegen` | Cosine similarity |
|---|---|---|---|---|
| `g16_h2o_def2qzvp`, `cartesian`, `ecp` | `def2-QZVP` (`5D/7F/9G`), `6D/10F`, HI ECP | HOMO, LUMO, virtuals | `1.4e-6` – `1.9e-5` | `>= 1 - 1e-9` |
| `g16_h2o_631gd` / `g16_ch2t_631gd_uhf` | Pople `SP` + `6D` (RHF & UHF) | HOMO, LUMO, MOs 10, 15 / α4,5 β3,4 | `1.2e-5` – `4.6e-5` | `0.9999999990` – `0.9999999999` |
| `g16_h2o_ccpvtz_5d10f` / `6d7f`, `ccpvqz_5d10f` | Mixed spherical/Cartesian (`d`–`g`) | HOMO, LUMO, MOs 30, 55, 60, 110 | `1.6e-5` – `8.5e-5` | `0.9999999964` – `0.9999999999` |
| `g16_h2o_ccpv5z` / `ccpv5z_cart` | Spherical & Cartesian `h` (`l=5`, 201 / 266 AOs) | HOMO, LUMO, MO 100, MO 195 | `1.5e-5` – `1.2e-4` | `0.9999999932` – `0.9999999999` |
| `g16_h2o_ccpv6z` | Spherical `h` & `i` (`l=6`, 322 AOs) | HOMO, LUMO, MO 182 (`h`-max), MO 290 (`i`-max) | `1.4e-5` – `1.4e-4` | `0.9999999908` – `0.9999999999` |
| `g16_h2o_ccpv6z_cart` | Cartesian `g`, `h` & `i` (462 AOs, `28I`) | HOMO, LUMO, MO 348 (`h`-max), MO 418 (`i`-max) | `1.3e-5` – `1.9e-4` | `0.9999999832` – `0.9999999999` |

The `~1e-4` relative L2 residual on 80³ reference cubes is the 6-decimal rounding of the grid step in `cubegen`'s cube header; `.log`-only loading agrees to the 5-decimal precision of `Pop=Full`.

## 6. Historical bugs

Recorded so regressions in subtle, visually plausible failure modes stay visible:

- **Cartesian `g`/`h`/`i` and per-`l` log flags (fixed in 1.10.0)**: Previously only `6D` and `10F` Cartesian shells were defined and detected in `.log` files, blocking or mismatching Cartesian `g`/`h`/`i` (`cc-pVQZ`–`cc-pV6Z`) jobs.
- **Rigid-scan population/orbital mismatch (fixed in 1.8.2, #58)**: A rigid scan that printed population analysis only at the first geometry showed that first point's orbital energies, charges, and dipole with the final point's structure and energy.
- **0-based MO numbers and cube filenames (fixed in 1.8.1, #48)**: Up to 1.8.0 the UI and cube filenames were 0-based (one lower than Gaussian's log/`cubegen`), while cube comments were 1-based.
- **Bohr-to-Angstrom constant mismatch in `.fchk` (fixed in 1.8.1, #49)**: `fchk.py` used `0.52917721067` while `mo_engine.py` converted back with `0.529177249`, scaling checkpoint molecules by `7.2e-8` and degrading `C^T S C` from `5.1e-8` to `1.0e-6`.
- **Overflowed core energies (`*****`), `Pop=Regular` diagram clicks, fractional HOMO/LUMO, `d(x^2-y^2)` rounding (fixed in 1.8.0, #34/#35/#40/#45)**: Core energies `< -999.99999 Eh` shifted orbital numbers; clicking HOMO in a `Pop=Regular` diagram could open `HOMO-4`'s cube; fractional occupations misidentified HOMO/LUMO; `d(x^2-y^2)` used `0.866025` instead of `sqrt(3)/2` (norm `0.9999991`).
- **Inherited `f`/`g` normalization and silent shell skipping (fixed before 1.0.0 in the shared engine)**: Old hand-typed `f` tables ignored `N(l,m,n)` topology differences (`f(z^3)` nodal cone 28.6° instead of 39.23°), `g` tables had unequal component norms (`g(+2)` ≈ 2× `g(+1)`), and unsupported shells were skipped without advancing `current_idx`.
