from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

# Allow direct execution from IDE run buttons that invoke `python test_smoke.py`.
ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from bcs.model import SiteSystem, anticommutator, is_hermitian


def test_smoke_construct_n2():
    system = SiteSystem(2)

    assert system.sites == 2
    assert system.dim == 4
    assert system.C.shape == (2, 4, 4)
    assert system.C_d.shape == (2, 4, 4)

    h = system.hamiltonian(J=1.0, V=1.0, U=1.0)
    assert h.shape == (4, 4)


def test_translation_and_potential_are_hermitian_for_real_params():
    system = SiteSystem(3)
    assert is_hermitian(system.translation(1.0))
    assert is_hermitian(system.potential(1.0))


def test_fermion_anticommutation_small_system():
    system = SiteSystem(3)
    ident = np.eye(system.dim)
    zero = np.zeros((system.dim, system.dim))

    for i in range(system.sites):
        for j in range(system.sites):
            lhs = anticommutator(system.C[i], system.C_d[j])
            if i == j:
                assert np.allclose(lhs, ident)
            else:
                assert np.allclose(lhs, zero)


if __name__ == "__main__":
    # Make "Run Python File" behave like a test run.
    import os
    import pytest

    os.chdir(Path(__file__).parent)
    raise SystemExit(pytest.main(["test_smoke.py", "-q"]))
