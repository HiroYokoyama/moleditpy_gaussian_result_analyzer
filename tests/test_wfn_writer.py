"""Tests for AIMPAC (.wfn) and AIMAll (.wfx) wavefunction export."""

from __future__ import annotations

import os
import re
import sys
import tempfile

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

cli = gui_harness.load_isolated("cli")
density = gui_harness.load_isolated("density")
wfn_writer = gui_harness.load_isolated("wfn_writer")
mo_analysis = gui_harness.load_isolated("mo_analysis")
mo_engine = gui_harness.load_isolated("mo_engine")
parser_mod = gui_harness.load_isolated("parser")

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs", "basic")


def _eval_wfx_density(wfx_text: str, points: np.ndarray) -> np.ndarray:
    """Independent minimal .wfx density evaluator for round-trip verification."""

    def section(name: str) -> str:
        m = re.search(
            rf"<{re.escape(name)}>(.*?)</{re.escape(name)}>",
            wfx_text,
            re.DOTALL,
        )
        assert m is not None, f"Missing <{name}>"
        return m.group(1)

    n_nuc = int(section("Number of Nuclei").strip())
    n_mo = int(section("Number of Occupied Molecular Orbitals").strip())
    n_prim = int(section("Number of Primitives").strip())
    coords = np.array(
        [float(x) for x in section("Nuclear Cartesian Coordinates").split()]
    ).reshape(n_nuc, 3)
    centers = np.array([int(x) - 1 for x in section("Primitive Centers").split()])
    types = np.array([int(x) for x in section("Primitive Types").split()])
    exps = np.array([float(x) for x in section("Primitive Exponents").split()])
    occs = np.array(
        [float(x) for x in section("Molecular Orbital Occupation Numbers").split()]
    )
    body = re.sub(
        r"<MO Number>.*?</MO Number>",
        "",
        section("Molecular Orbital Primitive Coefficients"),
        flags=re.DOTALL,
    )
    coeffs = np.array([float(x) for x in body.split()]).reshape(n_mo, n_prim)
    powers = np.array([wfn_writer.TYPE_POWERS[t - 1] for t in types])

    delta = points[:, None, :] - coords[centers][None, :, :]
    r2 = (delta**2).sum(axis=2)
    prim_vals = (
        (delta[:, :, 0] ** powers[None, :, 0])
        * (delta[:, :, 1] ** powers[None, :, 1])
        * (delta[:, :, 2] ** powers[None, :, 2])
        * np.exp(-exps[None, :] * r2)
    )
    phi = prim_vals @ coeffs.T
    return (phi * phi) @ occs


@pytest.mark.parametrize("fname", ["h2co_fk_5d7f.fchk", "h2co_fk_cart.fchk"])
def test_gaussian_spherical_and_cartesian_wfn_wfx_roundtrip(fname: str):
    path = os.path.join(SAMPLES, fname)
    parser = parser_mod.GaussianParser()
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        parser.load_fchk(fh.read())
    data = parser.data

    engine = wfn_writer.build_engine_from_shells(
        data["basis_set_shells"], mo_engine.BasisSetEngine
    )
    wf = wfn_writer.build_wavefunction_data(
        engine,
        data["coords"],
        data["atoms"],
        data["mo_coeffs"],
        data.get("orbital_energies"),
        canonical_fn=mo_analysis.canonical_mo_coeffs,
        title=fname,
        total_energy=data.get("scf_energy") or 0.0,
    )
    assert wf["n_electrons"] == 16

    wfn_text = wfn_writer.format_wfn(wf)
    wfx_text = wfn_writer.format_wfx(wf)
    assert "GAUSSIAN" in wfn_text and "END DATA" in wfn_text
    assert "<Number of Occupied Molecular Orbitals>" in wfx_text

    rows, weights = density.occupied_orbitals(
        data["mo_coeffs"], data.get("orbital_energies"), spin_density=False
    )
    matrix = np.column_stack(
        [mo_analysis.canonical_mo_coeffs(engine, r) for r in rows]
    )
    dens_eng = density.DensityEngine(engine, matrix, weights)

    rng = np.random.default_rng(42)
    coords = wf["coords_bohr"]
    pts = coords[rng.integers(0, len(coords), size=20)] + rng.normal(
        0.0, 0.8, size=(20, 3)
    )
    rho_ref = dens_eng.evaluate_mo_on_grid(None, pts).ravel()
    rho_wfx = _eval_wfx_density(wfx_text, pts)
    rel_err = np.max(np.abs(rho_wfx - rho_ref) / np.maximum(rho_ref, 1e-12))
    assert rel_err < 1e-11


def test_gaussian_cli_wfn_export(monkeypatch):
    pkg = cli.__package__
    monkeypatch.setitem(sys.modules, f"{pkg}.mo_analysis", mo_analysis)
    monkeypatch.setitem(sys.modules, f"{pkg}.mo_engine", mo_engine)
    monkeypatch.setitem(sys.modules, f"{pkg}.wfn_writer", wfn_writer)
    path = os.path.join(SAMPLES, "h2co_fk_5d7f.fchk")
    with tempfile.TemporaryDirectory() as tmp:
        out_wfx = os.path.join(tmp, "h2co.wfx")
        out_wfn = os.path.join(tmp, "h2co.wfn")
        assert cli.main(["wfn", path, "-o", out_wfx]) == 0
        assert cli.main(["wfn", path, "-o", out_wfn]) == 0
        with open(out_wfx, encoding="utf-8") as fh:
            assert "<Keywords>\n GTO\n</Keywords>" in fh.read()
        with open(out_wfn, encoding="utf-8") as fh:
            assert "END DATA" in fh.read()


def _eval_wfn_density(wfn_text: str, points: np.ndarray) -> np.ndarray:
    """Independent minimal .wfn density evaluator for round-trip verification."""
    lines = wfn_text.splitlines()
    m = re.search(
        r"(\d+)\s+MOL(?:ECULAR)?\s+ORBITALS?\s+(\d+)\s+PRIMITIVES?\s+(\d+)\s+NUCLEI",
        lines[1],
    )
    assert m is not None
    n_mo, n_prim, n_nuc = map(int, m.groups())
    num_re = re.compile(r"[-+]?\d*\.\d+(?:[DdEe][-+]?\d+)?")

    def to_float(s: str) -> float:
        return float(s.replace("D", "E").replace("d", "e"))

    coords = []
    centers, types, exps = [], [], []
    occs, coeffs = [], []
    for line in lines[2:]:
        up = line.strip().upper()
        if len(coords) < n_nuc and "(CENTRE" in up:
            vals = [to_float(x) for x in num_re.findall(line.split(")", 1)[1])]
            coords.append(vals[:3])
        elif up.startswith("CENTRE ASSIGNMENTS"):
            centers.extend(int(x) - 1 for x in line[20:].split())
        elif up.startswith("TYPE ASSIGNMENTS"):
            types.extend(int(x) for x in line[20:].split())
        elif up.startswith("EXPONENTS"):
            exps.extend(to_float(x) for x in num_re.findall(line[9:]))
        elif up.startswith("MO ") or up.startswith("MO"):
            occ_m = re.search(r"OCC\.?\s*NO\.?\s*=\s*(\S+)", line, re.IGNORECASE)
            assert occ_m is not None
            occs.append(to_float(occ_m.group(1)))
            coeffs.append([])
        elif up.startswith("END DATA"):
            break
        elif coeffs:
            coeffs[-1].extend(to_float(x) for x in num_re.findall(line))

    coords_arr = np.asarray(coords, dtype=float)
    centers_arr = np.asarray(centers, dtype=int)
    exps_arr = np.asarray(exps, dtype=float)
    occs_arr = np.asarray(occs, dtype=float)
    coeffs_arr = np.asarray(coeffs, dtype=float).reshape(n_mo, n_prim)
    powers = np.array([wfn_writer.TYPE_POWERS[t - 1] for t in types])

    delta = points[:, None, :] - coords_arr[centers_arr][None, :, :]
    r2 = (delta**2).sum(axis=2)
    prim_vals = (
        (delta[:, :, 0] ** powers[None, :, 0])
        * (delta[:, :, 1] ** powers[None, :, 1])
        * (delta[:, :, 2] ** powers[None, :, 2])
        * np.exp(-exps_arr[None, :] * r2)
    )
    phi = prim_vals @ coeffs_arr.T
    return (phi * phi) @ occs_arr


def test_gaussian_official_wfx_and_wfn_full_grid():
    ref_dir = os.path.join(os.path.dirname(__file__), "sample_outputs", "wfn_reference")
    parser = parser_mod.GaussianParser()
    with open(os.path.join(ref_dir, "g16_h2o.fchk"), encoding="utf-8") as fh:
        parser.load_fchk(fh.read())
    data = parser.data

    engine = wfn_writer.build_engine_from_shells(
        data["basis_set_shells"], mo_engine.BasisSetEngine
    )
    wf = wfn_writer.build_wavefunction_data(
        engine,
        data["coords"],
        data["atoms"],
        data["mo_coeffs"],
        data.get("orbital_energies"),
        canonical_fn=mo_analysis.canonical_mo_coeffs,
        title="g16_h2o",
        total_energy=data.get("scf_energy") or 0.0,
    )
    ours_wfx = wfn_writer.format_wfx(wf)
    ours_wfn = wfn_writer.format_wfn(wf)

    with open(os.path.join(ref_dir, "g16_h2o.wfx"), encoding="utf-8") as fh:
        official_wfx = fh.read()
    with open(os.path.join(ref_dir, "g16_h2o.wfn"), encoding="utf-8") as fh:
        official_wfn = fh.read()

    # 10x10x10 = 1000-point 3D grid covering the entire molecule
    lo = wf["coords_bohr"].min(axis=0) - 2.0
    hi = wf["coords_bohr"].max(axis=0) + 2.0
    gx, gy, gz = [np.linspace(lo[k], hi[k], 10) for k in range(3)]
    X, Y, Z = np.meshgrid(gx, gy, gz, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    rho_off_wfx = _eval_wfx_density(official_wfx, pts)
    rho_our_wfx = _eval_wfx_density(ours_wfx, pts)
    mask = rho_off_wfx > 1e-6
    assert mask.sum() > 500
    rel_wfx = np.max(np.abs(rho_our_wfx[mask] - rho_off_wfx[mask]) / rho_off_wfx[mask])
    assert rel_wfx < 1e-7

    rho_off_wfn = _eval_wfn_density(official_wfn, pts)
    rho_our_wfn = _eval_wfn_density(ours_wfn, pts)
    rel_wfn = np.max(np.abs(rho_our_wfn[mask] - rho_off_wfn[mask]) / rho_off_wfn[mask])
    assert rel_wfn < 1e-5


def test_wfn_writer_errors():
    with pytest.raises(wfn_writer.WfnExportError):
        wfn_writer.write_wavefunction("out.xyz", {})
    with pytest.raises(wfn_writer.WfnExportError):
        wfn_writer.build_wavefunction_data(None, [[0, 0, 0]], ["H"], {}, None)
