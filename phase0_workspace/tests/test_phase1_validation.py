from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from bcs.model import (
    SiteSystem,
    commutator,
    is_hermitian,
    noninteracting_many_body_energies,
)


def test_noninteracting_spectrum_matches_analytic_small_sizes():
    J = 1.1
    V = -0.35

    for n in (2, 3, 4):
        sys_n = SiteSystem(n)
        h = sys_n.hamiltonian(J=J, V=V, U=0.0)
        numeric = np.sort(np.linalg.eigvalsh(h))
        analytic = noninteracting_many_body_energies(n, J, V)
        assert np.allclose(numeric, analytic, atol=1e-10)


def test_term_isolation_translation_only_is_hermitian():
    sys_n = SiteSystem(4)
    t = sys_n.translation(J=0.8)
    assert is_hermitian(t)


def test_term_isolation_potential_only_has_expected_spectrum():
    n = 4
    V = 0.7
    sys_n = SiteSystem(n)
    p = sys_n.potential(V)
    numeric = np.sort(np.linalg.eigvalsh(p))

    expected = []
    for state in sys_n.basis_states:
        expected.append(V * sum(state))
    expected = np.array(sorted(expected))

    assert np.allclose(numeric, expected, atol=1e-10)


def test_term_isolation_coupling_only_is_hermitian():
    sys_n = SiteSystem(5)
    u_term = sys_n.coupling(U=0.9)
    assert is_hermitian(u_term)


def test_translation_and_potential_commute_with_total_particle_number():
    sys_n = SiteSystem(5)
    n_op = sys_n.total_number_operator()

    assert np.allclose(commutator(sys_n.translation(1.0), n_op), 0.0, atol=1e-10)
    assert np.allclose(commutator(sys_n.potential(1.0), n_op), 0.0, atol=1e-10)


def test_coupling_conserves_fermion_parity():
    sys_n = SiteSystem(5)
    parity = sys_n.parity_operator()
    u_term = sys_n.coupling(U=1.0)
    assert np.allclose(commutator(u_term, parity), 0.0, atol=1e-10)


if __name__ == "__main__":
    os.chdir(Path(__file__).parent)
    import pytest

    raise SystemExit(pytest.main(["test_phase1_validation.py", "-q"]))

