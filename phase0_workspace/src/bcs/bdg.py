"""BdG analytic route for the quadratic spinless BCS/Kitaev-like chain."""

from __future__ import annotations

import itertools as itt

import numpy as np


def build_normal_matrix(sites: int, J: float, V: float) -> np.ndarray:
    """
    Build normal (particle-conserving) matrix A for:
        -J Σ_x (c†_{x+1} c_x + h.c.) + V Σ_x n_x
    with periodic boundary conditions.
    """
    a = np.zeros((sites, sites), dtype=float)
    for x in range(sites):
        xx = (x + 1) % sites
        a[x, x] += V
        a[xx, x] += -J
        a[x, xx] += -J
    return a


def build_pairing_matrix(sites: int, U: float) -> np.ndarray:
    """
    Build antisymmetric pairing matrix Δ for:
        U Σ_x (c†_x c†_{x+1} + c_{x+1} c_x)
    with periodic boundary conditions.
    """
    delta = np.zeros((sites, sites), dtype=float)
    for x in range(sites):
        xx = (x + 1) % sites
        delta[x, xx] += U
        delta[xx, x] += -U
    return delta


def build_bdg_matrix(sites: int, J: float, V: float, U: float) -> np.ndarray:
    """
    BdG matrix in Nambu basis Ψ = (c, c†):
        H = 1/2 Ψ† H_BdG Ψ + 1/2 Tr(A)
    """
    a = build_normal_matrix(sites, J, V)
    delta = build_pairing_matrix(sites, U)
    top = np.hstack([a, delta])
    bottom = np.hstack([-delta.conj(), -a.T])
    return np.vstack([top, bottom])


def quasiparticle_energies(sites: int, J: float, V: float, U: float) -> np.ndarray:
    """Return positive BdG quasiparticle energies E_k >= 0."""
    h_bdg = build_bdg_matrix(sites, J, V, U)
    eigvals = np.linalg.eigvalsh(h_bdg)
    pos = eigvals[eigvals >= -1e-12]
    pos = np.clip(pos, 0.0, None)
    return np.sort(pos)[:sites]


def ground_state_energy(sites: int, J: float, V: float, U: float) -> float:
    """
    Exact quadratic-model ground state energy:
        E0 = 1/2 (Tr(A) - Σ_k E_k)
    """
    a = build_normal_matrix(sites, J, V)
    E = quasiparticle_energies(sites, J, V, U)
    return 0.5 * (np.trace(a) - np.sum(E))


def many_body_energies(sites: int, J: float, V: float, U: float) -> np.ndarray:
    """
    Exact many-body spectrum for quadratic Hamiltonian:
        E({n_k}) = E0 + Σ_k n_k E_k, n_k in {0,1}
    """
    e0 = ground_state_energy(sites, J, V, U)
    qp = quasiparticle_energies(sites, J, V, U)
    energies = []
    for occ in itt.product([0, 1], repeat=sites):
        energies.append(float(e0 + np.dot(np.asarray(occ, dtype=float), qp)))
    return np.array(sorted(energies))

