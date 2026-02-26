"""Scalable Hamiltonian construction and solvers for Stage 2.1."""

from __future__ import annotations

from math import comb
from typing import Literal

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import eigsh

from .model import SiteSystem

Parity = Literal["even", "odd"]


def _phase(state: tuple[int, ...], site: int) -> int:
    return -1 if (sum(state[:site]) % 2) else 1


def _apply_annihilation(state: tuple[int, ...], site: int):
    if state[site] == 0:
        return None
    sign = _phase(state, site)
    out = list(state)
    out[site] = 0
    return sign, tuple(out)


def _apply_creation(state: tuple[int, ...], site: int):
    if state[site] == 1:
        return None
    sign = _phase(state, site)
    out = list(state)
    out[site] = 1
    return sign, tuple(out)


def _apply_two(
    state: tuple[int, ...],
    left_kind: Literal["create", "ann"],
    left_site: int,
    right_kind: Literal["create", "ann"],
    right_site: int,
):
    # Right operator acts first.
    if right_kind == "create":
        right = _apply_creation(state, right_site)
    else:
        right = _apply_annihilation(state, right_site)

    if right is None:
        return None

    coef_r, state_r = right
    if left_kind == "create":
        left = _apply_creation(state_r, left_site)
    else:
        left = _apply_annihilation(state_r, left_site)

    if left is None:
        return None

    coef_l, state_l = left
    return coef_l * coef_r, state_l


def sector_states(
    system: SiteSystem,
    *,
    parity: Parity | None = None,
    n_particles: int | None = None,
) -> list[tuple[int, ...]]:
    if parity is not None and n_particles is not None:
        raise ValueError("Choose either parity or n_particles sectoring, not both.")

    states = system.basis_states
    if parity is not None:
        target = 0 if parity == "even" else 1
        return [s for s in states if (sum(s) % 2) == target]

    if n_particles is not None:
        if not (0 <= n_particles <= system.sites):
            raise ValueError("n_particles must satisfy 0 <= n_particles <= sites")
        return [s for s in states if sum(s) == n_particles]

    return list(states)


def sector_dimension(
    system: SiteSystem,
    *,
    parity: Parity | None = None,
    n_particles: int | None = None,
) -> int:
    if n_particles is not None:
        return comb(system.sites, n_particles)
    if parity is not None:
        return 2 ** (system.sites - 1)
    return system.dim


def build_sparse_hamiltonian(
    system: SiteSystem,
    *,
    J: float,
    V: float,
    U: float,
    parity: Parity | None = None,
    n_particles: int | None = None,
    site_weighted_potential: bool = False,
) -> csr_matrix:
    """
    Build Hamiltonian directly in the chosen basis sector as a sparse CSR matrix.

    Notes:
    - Number-sector restriction is valid only when U = 0 (pairing changes particle number by ±2).
    - Parity-sector restriction is valid for all U.
    """
    if n_particles is not None and abs(U) > 0:
        raise ValueError("n_particles sectors are incompatible with U != 0")

    states = sector_states(system, parity=parity, n_particles=n_particles)
    state_to_idx = {s: i for i, s in enumerate(states)}
    dim = len(states)
    sites = system.sites

    rows: list[int] = []
    cols: list[int] = []
    data: list[float] = []

    for col, state in enumerate(states):
        # Potential diagonal contribution
        diag = 0.0
        for x in range(sites):
            coeff = (x + 1) * V if site_weighted_potential else V
            diag += coeff * state[x]
        if diag != 0.0:
            rows.append(col)
            cols.append(col)
            data.append(diag)

        for x in range(sites):
            xx = (x + 1) % sites

            # Translation: -J (c†_{x+1} c_x + c†_x c_{x+1})
            hop1 = _apply_two(state, "create", xx, "ann", x)
            if hop1 is not None:
                amp, out_state = hop1
                row = state_to_idx.get(out_state)
                if row is not None:
                    rows.append(row)
                    cols.append(col)
                    data.append(-J * amp)

            hop2 = _apply_two(state, "create", x, "ann", xx)
            if hop2 is not None:
                amp, out_state = hop2
                row = state_to_idx.get(out_state)
                if row is not None:
                    rows.append(row)
                    cols.append(col)
                    data.append(-J * amp)

            # Pairing: U (c†_x c†_{x+1} + c_{x+1} c_x)
            pair_create = _apply_two(state, "create", x, "create", xx)
            if pair_create is not None:
                amp, out_state = pair_create
                row = state_to_idx.get(out_state)
                if row is not None:
                    rows.append(row)
                    cols.append(col)
                    data.append(U * amp)

            pair_ann = _apply_two(state, "ann", xx, "ann", x)
            if pair_ann is not None:
                amp, out_state = pair_ann
                row = state_to_idx.get(out_state)
                if row is not None:
                    rows.append(row)
                    cols.append(col)
                    data.append(U * amp)

    h = coo_matrix((data, (rows, cols)), shape=(dim, dim), dtype=float).tocsr()
    return h


def ground_state_energy_sparse(
    system: SiteSystem,
    *,
    J: float,
    V: float,
    U: float,
    parity: Parity | None = None,
    n_particles: int | None = None,
    site_weighted_potential: bool = False,
) -> float:
    h = build_sparse_hamiltonian(
        system,
        J=J,
        V=V,
        U=U,
        parity=parity,
        n_particles=n_particles,
        site_weighted_potential=site_weighted_potential,
    )

    if h.shape[0] == 1:
        return float(h[0, 0])

    vals = eigsh(h, k=1, which="SA", return_eigenvectors=False)
    return float(np.real(vals[0]))

