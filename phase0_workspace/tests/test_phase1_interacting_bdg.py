from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from bcs.bdg import many_body_energies
from bcs.model import SiteSystem, is_hermitian


def legacy_asymmetric_pairing(system: SiteSystem, U: float) -> np.ndarray:
    """Reproduce old asymmetric coupling prefactor bug."""
    cp = np.zeros((system.dim, system.dim), dtype=float)
    for x in range(system.sites):
        xx = (x + 1) % system.sites
        cp += U * (system.C_d[x] @ system.C_d[xx]) + (system.C[xx] @ system.C[x])
    return cp


def test_interacting_many_body_spectrum_matches_bdg_n4():
    n = 4
    J, V, U = 1.0, 0.35, 0.8
    system = SiteSystem(n)

    ed = np.sort(np.linalg.eigvalsh(system.hamiltonian(J=J, V=V, U=U)))
    bdg = many_body_energies(n, J=J, V=V, U=U)
    assert np.allclose(ed, bdg, atol=1e-9)


def test_interacting_many_body_spectrum_matches_bdg_n6():
    n = 6
    J, V, U = 1.0, -0.2, 1.1
    system = SiteSystem(n)

    ed = np.sort(np.linalg.eigvalsh(system.hamiltonian(J=J, V=V, U=U)))
    bdg = many_body_energies(n, J=J, V=V, U=U)
    assert np.allclose(ed, bdg, atol=1e-8)


def test_legacy_asymmetric_pairing_breaks_hermiticity_for_u_not_1():
    system = SiteSystem(6)
    # U != 1 exposes the missing prefactor bug on the annihilation term.
    h_bad = system.translation(1.0) + system.potential(0.3) + legacy_asymmetric_pairing(system, 0.6)
    assert not is_hermitian(h_bad, atol=1e-10)


if __name__ == "__main__":
    os.chdir(Path(__file__).parent)
    import pytest

    raise SystemExit(pytest.main(["test_phase1_interacting_bdg.py", "-q"]))

