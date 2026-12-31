"""What a Gaussian output gives for the isotropic EPR spectrum, and why it may not."""

import numpy as np

from .fchk import _SYMBOLS

# Nuclear spins, which the output has only for the most abundant isotope while the
# couplings are those of a magnetic one.
_SPINS = {
    0.5: "1H 3H 3He 13C 15N 19F 29Si 31P 57Fe 77Se 89Y 103Rh 107Ag 109Ag 111Cd 113Cd "
    "115Sn 117Sn 119Sn 123Te 125Te 129Xe 169Tm 171Yb 183W 187Os 195Pt 199Hg 203Tl "
    "205Tl 207Pb",
    1.0: "2H 6Li 14N",
    1.5: "7Li 9Be 11B 21Ne 23Na 33S 35Cl 37Cl 39K 41K 53Cr 61Ni 63Cu 65Cu 69Ga 71Ga "
    "75As 79Br 81Br 87Rb 131Xe 135Ba 137Ba 155Gd 157Gd 159Tb 189Os 191Ir 193Ir 197Au "
    "201Hg",
    2.5: "17O 25Mg 27Al 47Ti 55Mn 67Zn 85Rb 91Zr 95Mo 97Mo 99Ru 101Ru 105Pd 121Sb 127I "
    "141Pr 151Eu 153Eu 161Dy 163Dy 173Yb 185Re 187Re",
    3.0: "10B",
    3.5: "43Ca 45Sc 49Ti 51V 59Co 123Sb 133Cs 139La 143Nd 145Nd 147Sm 149Sm 165Ho "
    "167Er 175Lu 177Hf 181Ta",
    4.5: "73Ge 83Kr 87Sr 93Nb 99Tc 113In 115In 179Hf 209Bi",
}
_SPIN_OF = {name: spin for spin, names in _SPINS.items() for name in names.split()}


def epr_values(data):
    """Calculated values for the spectrum window.

    ``reasons`` is not empty when no spectrum can be drawn from calculated values
    alone. ``g`` lists (name, g(iso)) and may be empty. ``missing`` maps a reason to
    the (index, symbol) of the nuclei without a usable coupling.
    """
    source = data.get("hyperfine_source") or {}
    atoms = {
        i: symbol
        for i, symbol in enumerate(data.get("atoms") or [], start=1)
        if symbol in _SYMBOLS[1:]
    }
    charges = data.get("nuclear_charges") or []
    nuclei, no_core, no_spin, uncovered = [], [], [], dict(atoms)
    for n in data.get("hyperfine") or []:
        index, symbol, coupling = n["atom_idx"], n["atom_sym"], n["fermi"][1]
        if coupling is None or atoms.get(index) != symbol:
            continue
        uncovered.pop(index)
        isotope = f"{n['isotope']}{symbol}"
        if index <= len(charges) and charges[index - 1] < _SYMBOLS.index(symbol):
            no_core.append((index, symbol))
        elif isotope not in _SPIN_OF:
            no_spin.append((index, symbol))
        else:
            nuclei.append(
                {
                    "index": index,
                    "symbol": symbol,
                    "isotope": isotope,
                    "spin": _SPIN_OF[isotope],
                    "a_mhz": coupling,
                }
            )
    missing = {
        "No calculated coupling, no splitting drawn": list(uncovered.items()),
        "Core replaced by an ECP, no splitting drawn": no_core,
        "Nuclear spin of the isotope not known, no splitting drawn": no_spin,
    }
    g = data.get("g_tensor") or {}
    return {
        "reasons": _reasons(data, source, nuclei),
        "g": [("g tensor", _isotropic(g["tensor"]))]
        if g and not g.get("outdated")
        else [],
        "nuclei": nuclei,
        "missing": {k: v for k, v in missing.items() if v},
        "label": "A(iso)",
        "source": "A(iso) as printed by Gaussian (Fermi contact, "
        f"{source.get('density') or 'SCF'} density).",
    }


def _isotropic(tensor):
    """Mean of the principal values of g, which need not be symmetric."""
    g = np.array(tensor, dtype=float)
    return float(np.sqrt(np.linalg.eigvalsh(g @ g.T)).mean())


def _reasons(data, source, nuclei):
    if not nuclei:
        return [
            "This output has no isotropic hyperfine coupling to draw a spectrum from. "
            "Gaussian prints the Isotropic Fermi Contact Couplings in the population "
            "analysis of an open-shell calculation."
        ]
    reasons = []
    if data.get("mult") != 2:
        reasons.append(
            f"The couplings belong to a state of multiplicity {data.get('mult')}. The "
            "spectrum is that of one unpaired electron (S = 1/2)."
        )
    if source.get("oniom"):
        reasons.append(
            "The couplings are those of one part of an ONIOM calculation, not of the "
            "whole molecule."
        )
    if source.get("restricted") and source.get("density", "SCF") == "SCF":
        reasons.append(
            "An ROHF density has no spin polarization, so that its isotropic couplings "
            "are not meaningful."
        )
    if data.get("tddft") and source.get("density", "SCF") != "SCF":
        reasons.append("The couplings are those of an excited-state density.")
    if source.get("outdated"):
        reasons.append(
            "The couplings were printed for an earlier structure than the last one."
        )
    return reasons
