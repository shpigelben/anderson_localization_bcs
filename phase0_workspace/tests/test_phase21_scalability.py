from __future__ import annotations

import os
import sys
from math import comb
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from bcs.model import SiteSystem
from bcs.scalable import (
    build_sparse_hamiltonian,
    ground_state_energy_sparse,
    sector_dimension,
    sector_states,
)


def test_sparse_full_hamiltonian_matches_dense_small_n():
    system = SiteSystem(4)
    dense = system.hamiltonian(J=1.0, V=0.4, U=0.8)
    sparse = build_sparse_hamiltonian(system, J=1.0, V=0.4, U=0.8).toarray()
    assert np.allclose(dense, sparse, atol=1e-10)


def test_sparse_ground_energy_matches_dense_small_n():
    system = SiteSystem(6)
    J, V, U = 1.0, 0.5, 0.7
    dense_e0 = float(np.min(np.linalg.eigvalsh(system.hamiltonian(J=J, V=V, U=U))))

    e_even = ground_state_energy_sparse(system, J=J, V=V, U=U, parity="even")
    e_odd = ground_state_energy_sparse(system, J=J, V=V, U=U, parity="odd")
    sparse_e0 = min(e_even, e_odd)

    assert abs(dense_e0 - sparse_e0) < 1e-9


def test_parity_sector_dimensions():
    system = SiteSystem(7)
    assert sector_dimension(system, parity="even") == 2 ** (system.sites - 1)
    assert sector_dimension(system, parity="odd") == 2 ** (system.sites - 1)
    assert len(sector_states(system, parity="even")) == 2 ** (system.sites - 1)
    assert len(sector_states(system, parity="odd")) == 2 ** (system.sites - 1)


def test_number_sector_dimension_and_projection_u0():
    system = SiteSystem(6)
    npart = 2
    J, V, U = 0.9, -0.2, 0.0
    dense = system.hamiltonian(J=J, V=V, U=U)

    states = sector_states(system, n_particles=npart)
    indices = [system.basis_states.index(s) for s in states]
    dense_sector = dense[np.ix_(indices, indices)]

    sparse_sector = build_sparse_hamiltonian(
        system, J=J, V=V, U=U, n_particles=npart
    ).toarray()

    assert sector_dimension(system, n_particles=npart) == comb(system.sites, npart)
    assert np.allclose(dense_sector, sparse_sector, atol=1e-10)


def test_number_sector_with_nonzero_u_raises():
    system = SiteSystem(6)
    with pytest.raises(ValueError):
        build_sparse_hamiltonian(system, J=1.0, V=0.3, U=0.8, n_particles=3)


if __name__ == "__main__":
    os.chdir(Path(__file__).parent)
    raise SystemExit(pytest.main(["test_phase21_scalability.py", "-q"]))

