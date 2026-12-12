# How molecular orbitals are evaluated

Reference for `gaussian_result_analyzer/mo_engine.py`, which turns the basis set
and MO coefficients parsed out of an Gaussian output file into values on a 3-D
grid, and then into a Gaussian cube file.

The intent is that anyone changing this file can check their work against
something other than "the picture still looks like an orbital" — see
[Verifying a change](#verifying-a-change) at the end.

## The quantity being computed

A molecular orbital is a linear combination of atom-centred basis functions:

```
psi_i(r) = sum_mu  C[mu][i] * phi_mu(r)
```

`C` comes from Gaussian's `MOLECULAR ORBITALS` block (`parser.parse_mo_coeffs`),
and each `phi_mu` is a contracted Gaussian built from the `BASIS SET IN INPUT
FORMAT` block (`parser.parse_basis_set`). `BasisSetEngine.evaluate_mo_on_grid`
sums that expression over every grid point.

Everything below is about getting `phi_mu` exactly right. Getting it *nearly*
right is the failure mode this document exists to prevent: a mis-normalized
basis function still produces a plausible-looking orbital with lobes in the
right places and the right symmetry, and only reveals itself when you measure
a nodal angle.

## Primitives

A Cartesian Gaussian primitive of angular momentum `(l, m, n)` is

```
g(r) = N(alpha, l, m, n) * x^l y^m z^n * exp(-alpha * r^2)
```

`N` is `_normalization_prefactor` and makes the primitive unit-normalized
(`integral |g|^2 dV = 1`):

```
N = (2*alpha/pi)^(3/4) * sqrt( (8*alpha)^L * l! m! n! / ((2l)! (2m)! (2n)!) )
```

with `L = l + m + n`. This follows from the standard form

```
N = (2*alpha/pi)^(3/4) * (4*alpha)^(L/2) / sqrt((2l-1)!! (2m-1)!! (2n-1)!!)
```

by substituting `(2l-1)!! = (2l)! / (2^l l!)`.

**The part that matters:** `N` depends on how `L` is *distributed* across the
three axes, not just on `L`. For an f shell,

```
N(0,0,3) / N(2,0,1) = 1/sqrt(5)
```

so `z^3` and `x^2 z` are scaled differently even though both are f functions.

## Shells

A shell shares one set of exponents and contraction coefficients across all
its components. `_precompute_shells` folds the contraction coefficients, the
per-primitive `N`, and the component weight into a single coefficient array,
so evaluation is a dot product against `exp(-alpha_k r^2)` per shell.

Components per shell type, in the order Gaussian emits them:

| type | shell | count | order |
|---|---|---|---|
| 0 | S | 1 | — |
| 1 | P | 3 | px, py, pz |
| 2 | D (Cartesian, `6D`) | 6 | xx, yy, zz, xy, xz, yz |
| 2 | D (spherical) | 5 | m = 0, +1, −1, +2, −2 |
| 3 | F (Cartesian, `10F`) | 10 | xxx, yyy, zzz, xyy, xxy, xxz, xzz, yzz, yyz, xyz |
| 3 | F (spherical) | 7 | m = 0, +1, −1, +2, −2, +3, −3 |
| 4 | G (Cartesian) | 15 | zzzz, yzzz, …, xxxx (Gaussian lexicographic order) |
| 4 | G (spherical) | 9 | m = 0, +1, −1, …, +4, −4 |
| 5 | H (Cartesian) | 21 | zzzzz, yzzzz, …, xxxxx |
| 5 | H (spherical) | 11 | m = 0, +1, −1, …, +5, −5 |
| 6 | I (Cartesian) | 28 | zzzzzz, yzzzzz, …, xxxxxx |
| 6 | I (spherical) | 13 | m = 0, +1, −1, …, +6, −6 |

Which form a job used depends on its basis set and on `5D`/`6D`/`7F`/`10F`, so the
parser reads it from the function labels of the MO table and marks each shell
`cartesian`. Each Cartesian function is normalized on its own, so `xx` and `xy` both
have unit norm. `SP` shells are split into an S shell and a P shell.

## Refusing what cannot be rendered exactly

Anything beyond I (K shells, `l >= 7`)
has no definitions here. `_precompute_shells` raises `UnsupportedBasisError`
rather than skipping the shell: skipping left `start_idx` unset and
`current_idx` unadvanced, so every later shell read the wrong slice of the MO
coefficient vector — a silently wrong orbital with nothing on screen to say
so.

`mo_analysis` adds a second, broader guard. Gaussian prints one coefficient per
basis function, so if `len(coeffs) != engine.n_basis` the basis set that was
rebuilt is not the one the coefficients belong to — most often a shell
`parser.parse_basis_set` did not recognise, since it only matches the letters
`S P D F G H I`. That mismatch used to be absorbed by `min(len(raw), n_basis)`,
which silently truncated the vector and left every coefficient after the gap
paired with the wrong basis function.

Both refusals surface as a dialog naming the cause. Prefer adding that kind
of guard over a best-effort render: a partially-correct orbital is
indistinguishable from a correct one by eye.

## Spherical components: the subtle part

Each spherical component is written as a weighted sum of Cartesian monomials.
For example `f(z^3)` should have the shape of the real solid harmonic

```
r^3 * Y_30  ~  z(5z^2 - 3r^2)  =  2z^3 - 3x^2 z - 3y^2 z
```

The trap is that `(2, -3, -3)` are the coefficients on the **raw monomials**,
while the engine evaluates **normalized** Cartesian functions
`N(l,m,n) * x^l y^m z^n`. Because `N(0,0,3) != N(2,0,1)`, feeding the raw
coefficients through produces a different polynomial:

```
0.894 z^3 - 3x^2 z - 3y^2 z        (wrong — not proportional to any Y_lm)
```

The nodal cone moves from 39.2° to 28.6°, and the lobe proportions are wrong.
It still renders as a recognisable f orbital.

`_build_sph_defs` handles both halves of the correction:

1. **Shape** — divide each raw coefficient by `N(l,m,n)`, recovering the
   intended polynomial in the normalized-Cartesian basis.
2. **Scale** — normalize the whole component so `<phi|phi> = 1`, using the
   exact angular overlap from `_angular_overlap`. This matches s/p/d, which
   are already unit-normalized, so components of different `l` mix correctly
   inside one MO.

The angular overlap is closed-form. For monomials `a` and `b` in the same
shell the radial part cancels, leaving

```
S(a,b) = 2^L * (A-1)!! (B-1)!! (C-1)!! * N(a) * N(b)
```

where `A = a_x + b_x` and so on, zero if any of `A`, `B`, `C` is odd. The
`2^L` is chosen so a single monomial has `S(a,a) = 1`.

Only the polynomials are hand-written; every constant is derived. This is
deliberate — the d table was hand-derived and correct in shape, but the f and g
tables were hand-derived and wrong in two different ways. The d table still
carries its own weights; `d(x^2-y^2)` uses `np.sqrt(3) / 2`, since the 6-digit
`0.866025` it had until 1.8.0 left that function at norm 0.9999991.

## Historical bugs

Both were fixed in v3.12.0. They are recorded here because both were live for
a long time and neither was visually obvious.

- **f shells** used one hand-typed scalar per component, applied to
  components mixing different `N` topologies. Five of the seven were
  distorted; m = ±2 were correct by luck, being the only ones whose monomials
  share a topology.
- **g shells** did divide by `N`, but used hand-typed angular prefactors that
  disagreed *between* components — `g(+2)` came out with about twice the norm
  of `g(+1)`, so lobes of one component dominated others in a mixed MO.
- **Cartesian g/h/i and mixed spherical/Cartesian flags (before 1.10.0)**:
  the engine only held Cartesian definitions for d and f, and the `.log`
  parser only marked `cartesian_d` and `cartesian_f`. Jobs using `6D 10F`
  with g, h or i shells (`cc-pVQZ`, `cc-pV5Z`, `cc-pV6Z`) were blocked or, if
  read from a log without per-l Cartesian flags, would have mismatched the MO
  table length. Gaussian orders Cartesian shells for `L >= 4` lexicographically
  from `Z^L` down to `X^L` (`ZZZZ, YZZZ, YYZZ, …, XXXX`), distinct from its
  hand-ordered `6D` and `10F` tables.

## Orbital numbers

An MO dict's `id` is the column number Gaussian prints above it, minus one, and
its key is `"<id>_<spin>"`. That stays the internal numbering. Everything the
user sees carries Gaussian's own number, `id + 1` (`utils.mo_number`), as the
log, `cubegen` and the checkpoint do: the MO tree and its CSV export, the
comparison window, the energy diagram's tooltip and prompts, status and error
messages, TD-DFT transitions (`8 -> 9`, as printed), and cube files, named
`<job>_MO_<n>.cube` (`<job>_MO_<n>_a.cube` / `_b` for unrestricted runs) in
`<job>_cubes`. `CalcWorker` has always written the 1-based number into the
cube's first comment line (`MO 93_restricted`).

Up to 1.8.0 the tree showed the `id`, so the row "93" was Gaussian's MO 94,
the cube of Gaussian's MO 93 was written as `..._MO_92.cube` under a comment
reading 93, and TD-DFT transitions were shifted down by one to match. The
picture for each row was the orbital its key named; only the numbers were off.
A cube left over from those versions is still named from 0, so the file now
named for orbital 93 may hold orbital 94. Before a cached cube is reused (the
tree's green rows, auto-load on selection, the context menu, the comparison
window and the energy diagram), `utils.cube_holds_other_orbital` reads its
comment line; a cube that names another orbital or spin is ignored and
regenerated in place. A cube with no such comment, from another program, is
used as before.

`Pop=Regular` prints only the five highest occupied and five lowest virtual
orbitals, so such a table starts above orbital 1. The energy diagram therefore
passes each level's `id`, not its position in the list, to
`generate_specific_orbital` and to the cube-file lookup; before 1.8.0 a click
on HOMO in such a table could load the HOMO-4 cube. An orbital energy below
-999.99999 Eh overflows its F10.5 field and prints as asterisks; it is stored as
0 so the orbitals after it keep their numbers, and the command line picks the
HOMO and LUMO by `id` rather than by energy.

## Grid and cube output

`CalcWorker` builds a padded bounding box around the molecule, evaluates the
MO on it, and writes a Gaussian cube. Cube geometry is in **Bohr**; the
molecule is stored in Angstrom, so the engine converts on the way in
(`mo_analysis.get_engine`) and `vis.py` converts back on the way out.

Every conversion uses one constant, `utils.BOHR_TO_ANGSTROM = 0.529177249`,
the value `mo_engine.py` (shared with the ORCA, GAMESS and Molden plugins)
converts with: `fchk.py` from the checkpoint's Bohr to Angstrom, `get_engine`
back to Bohr for the shell centres, and `vis.py` for cubes. A checkpoint's
coordinates therefore reach the engine as the file stores them, to one
rounding. Up to 1.8.0 `fchk.py` used CODATA 2014's 0.52917721067 while the
dialog converted back with 0.529177249, which scaled a checkpoint-only
molecule by 7e-8 and left `C^T S C` through the dialog's engine at 1.0e-6
instead of the 5.1e-8 the checkpoint's nine digits allow
(`tests/test_mo_reference_gaussian.py`).

A negative voxel count on the `NX` line means the grid is already in Angstrom —
`vis._build_grid` honours that flag rather than converting unconditionally.

Cube values are written Z-fastest (C order); PyVista's `StructuredGrid`
expects points X-fastest (F order), which is why `_build_grid` reshapes and
re-flattens rather than passing the array straight through.

## Verifying a change

Anything touching the basis functions should be checked numerically, not
visually. Three independent checks, all in `tests/test_mo_engine.py`:

**1. Shape against an external reference.** A pure basis function must be
radial × `Y_lm`. This is convention-independent: a program's normalization
convention fixes an overall constant per component, it cannot make the
angular part something that is not a spherical harmonic. Compare against
`scipy.special.sph_harm_y` on random directions; cosine similarity must be
1.000000 for every component.

**2. Normalization.** Every component of every shell must integrate to 1
against itself. `TestSphericalShellNormalization` does this on a spherical
quadrature grid. Unequal norms within a shell mean the same MO coefficients
produce the wrong linear combination.

**3. Nodal angles.** These have closed forms and are the most sensitive to
the errors above:

| function | condition | angle from +z |
|---|---|---|
| f(z^3) | 5cos²θ = 3 | 39.23° |
| g(z^4) | cos²θ = (3 ± 2√(6/5))/7 | 30.56°, 70.12° |

A distorted component still has the right symmetry and sign pattern, so
these angles are usually the first thing to move.

`tests/test_bugfix_gaussian_mo.py` adds three checks that go further:

- every pure d, f and g component has angular norm 1 to 1e-12, computed from
  `_angular_overlap` (the old `d(x^2-y^2)` failed at 9.3e-7);
- each component, evaluated by the engine, is a positive constant multiple of
  the standard real solid harmonic in Gaussian's order (0, +1, −1, +2, −2, …)
  to 1e-10 on 40 random directions, so the order has no extra signs;
- for six checkpoints (SP shells with 6D, pure d and f, Cartesian d and f,
  pure g, UHF, ROHF), `C^T S C` over every orbital, with analytic overlaps
  over the engine's own basis functions, is the identity to 3e-7, the
  precision the checkpoint stores (9.8e-7 before the `d(x^2-y^2)` fix).

## Reference agreement (s through i)

`tests/test_mo_reference_gaussian_high_l.py` compares the engine directly
against Gaussian 16 `cubegen` (80³ grids, fixed phase, no sign flip allowed)
across Pople `SP` shells, mixed `5D 10F` / `6D 7F` basis sets, and spherical
and Cartesian `cc-pV5Z` (`h`, `l=5`) and `cc-pV6Z` (`i`, `l=6`) on H₂O and
triplet CH₂:

| Job | Basis / shells | Tested MOs (incl. high-l virtuals) | rel. L2 vs `cubegen` | Cosine similarity |
|---|---|---|---|---|
| `g16_h2o_631gd` / `g16_ch2t_631gd_uhf` | `SP` + `6D` (RHF & UHF) | HOMO, LUMO, MOs 10, 15 / α4,5 β3,4 | `1.2e-5` – `4.6e-5` | `0.9999999990` – `0.9999999999` |
| `g16_h2o_ccpvtz_5d10f` / `6d7f`, `ccpvqz_5d10f` | Mixed spherical/Cartesian (`d`–`g`) | HOMO, LUMO, MOs 30, 55, 60, 110 | `1.6e-5` – `8.5e-5` | `0.9999999964` – `0.9999999999` |
| `g16_h2o_ccpv5z` / `ccpv5z_cart` | Spherical & Cartesian `h` (`l=5`, 201 / 266 AOs) | HOMO, LUMO, MO 100, MO 195 | `1.5e-5` – `1.2e-4` | `0.9999999932` – `0.9999999999` |
| `g16_h2o_ccpv6z` | Spherical `h` & `i` (`l=6`, 322 AOs) | HOMO, LUMO, MO 182 ($h$-max, $\sum c_h^2=4.32$), MO 290 ($i$-max, $\sum c_i^2=0.83$) | `1.4e-5` – `1.4e-4` | `0.9999999908` – `0.9999999999` |
| `g16_h2o_ccpv6z_cart` | Cartesian `g`, `h` & `i` (462 AOs, 28I) | HOMO, LUMO, MO 348 ($h$-max), MO 418 ($i$-max) | `1.3e-5` – `1.9e-4` | `0.9999999832` – `0.9999999999` |

The remaining `~1e-4` relative L2 residual on the printed cube grid comes from
`cubegen`'s 6-decimal rounding of the grid step in the cube header; `.log`-only
loading agrees to the 5-decimal precision of Gaussian's `Pop=Full` MO table.
