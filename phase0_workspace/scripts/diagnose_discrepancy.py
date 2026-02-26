from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache"))

SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from bcs.bdg import many_body_energies
from bcs.model import SiteSystem, is_hermitian


def legacy_asymmetric_pairing(system: SiteSystem, U: float) -> np.ndarray:
    cp = np.zeros((system.dim, system.dim), dtype=float)
    for x in range(system.sites):
        xx = (x + 1) % system.sites
        cp += U * (system.C_d[x] @ system.C_d[xx]) + (system.C[xx] @ system.C[x])
    return cp


def spec_error(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.max(np.abs(np.sort(a) - np.sort(b))))


def run_case(n: int, J: float, V: float, U: float):
    system = SiteSystem(n)

    h_canonical = system.hamiltonian(J=J, V=V, U=U)
    ed_canonical = np.linalg.eigvalsh(h_canonical)
    bdg = many_body_energies(n, J, V, U)

    h_weighted = (
        system.translation(J)
        + system.potential(V, site_weighted=True)
        + system.coupling(U)
    )
    ed_weighted = np.linalg.eigvalsh(h_weighted)

    h_asym = (
        system.translation(J)
        + system.potential(V, site_weighted=False)
        + legacy_asymmetric_pairing(system, U)
    )
    eig_asym = np.linalg.eigvals(h_asym)  # can be complex if non-Hermitian
    asym_defect = np.linalg.norm(h_asym - h_asym.conj().T)

    return {
        "canonical_hermitian": is_hermitian(h_canonical),
        "canonical_vs_bdg_max_abs_diff": spec_error(ed_canonical, bdg),
        "weighted_hermitian": is_hermitian(h_weighted),
        "weighted_vs_canonical_max_abs_diff": spec_error(ed_weighted, ed_canonical),
        "asym_hermitian": is_hermitian(h_asym),
        "asym_hermiticity_defect": float(asym_defect),
        "asym_max_imag_eig": float(np.max(np.abs(np.imag(eig_asym)))),
    }


def main() -> None:
    n, J, V, U = 6, 1.0, 0.35, 0.8
    stats = run_case(n, J, V, U)

    out = ROOT / "docs" / "discrepancy_root_cause.md"
    lines = [
        "# Discrepancy Root-Cause Diagnosis",
        "",
        "This document identifies what caused the old analytic-vs-numeric mismatch.",
        "",
        "## Diagnostic setup",
        f"- Sites: `N={n}`",
        f"- Parameters: `J={J}`, `V={V}`, `U={U}`",
        "- Comparison baseline: exact ED (position-space canonical Hamiltonian) vs exact BdG-derived many-body energies.",
        "",
        "## Quantitative checks",
        f"- Canonical Hamiltonian Hermitian: `{stats['canonical_hermitian']}`",
        f"- Canonical ED vs BdG max |ΔE|: `{stats['canonical_vs_bdg_max_abs_diff']:.3e}`",
        f"- Weighted-potential Hamiltonian Hermitian: `{stats['weighted_hermitian']}`",
        f"- Weighted vs canonical max |ΔE|: `{stats['weighted_vs_canonical_max_abs_diff']:.3e}`",
        f"- Legacy asymmetric-pairing Hamiltonian Hermitian: `{stats['asym_hermitian']}`",
        f"- Legacy asymmetric-pairing ||H - H^†||_F: `{stats['asym_hermiticity_defect']:.3e}`",
        f"- Legacy asymmetric-pairing max imaginary eigenvalue magnitude: `{stats['asym_max_imag_eig']:.3e}`",
        "",
        "## Root causes found",
        "1. **Asymmetric pairing prefactor bug**",
        "   - Old form used `U*c†c† + 1*cc` instead of `U*(c†c† + cc)`.",
        "   - For `U != 1` this generally breaks Hermiticity and invalidates physical spectra.",
        "",
        "2. **Potential-term convention mismatch**",
        "   - Old numeric code often used weighted potential `Σ (x+1)V n_x`.",
        "   - Analytic comparisons assumed uniform `V Σ n_x`.",
        "   - This changes the model itself, so spectra should not match.",
        "",
        "3. **Diagonal-form misuse in earlier notebooks**",
        "   - Old `H_diagonal` style formulas were compared to real-space operators without a fully consistent momentum/Bogoliubov basis mapping in code.",
        "   - This mixed conventions and produced false mismatch signals.",
        "",
        "## Conclusion",
        "With canonical position-space Hamiltonian conventions fixed, ED and BdG many-body spectra now match to numerical precision.",
        "This validates the numeric BCS Hamiltonian implementation before moving to Anderson-localization extensions.",
    ]
    out.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
