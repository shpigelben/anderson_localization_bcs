"""Canonical Phase-0 implementation of the finite-site BCS model."""

from __future__ import annotations

import itertools as itt
from typing import Iterable

import numpy as np
from scipy.linalg import expm


def commutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return the commutator [A, B] = AB - BA."""
    return a @ b - b @ a


def anticommutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return the anticommutator {A, B} = AB + BA."""
    return a @ b + b @ a


def is_hermitian(operator: np.ndarray, atol: float = 1e-10) -> bool:
    """Check whether an operator is Hermitian within tolerance."""
    return np.allclose(operator, operator.conj().T, atol=atol)


class SiteSystem:
    """Finite fermionic site system in occupation-number basis."""

    def __init__(self, sites: int):
        if sites <= 0:
            raise ValueError("sites must be a positive integer")

        self.sites = int(sites)
        self.dim = 2 ** self.sites

        self.basis_states = self._build_states()
        self.basis_vectors = np.eye(self.dim, dtype=np.int8)
        self._state_to_index = {state: i for i, state in enumerate(self.basis_states)}
        self.C, self.C_d = self._build_ladder_operators()

    def _build_states(self) -> list[tuple[int, ...]]:
        states = list(itt.product([0, 1], repeat=self.sites))
        # Keep legacy ordering: increasing particle count.
        states.sort(key=sum)
        return [tuple(state) for state in states]

    def _build_ladder_operators(self) -> tuple[np.ndarray, np.ndarray]:
        c = np.zeros((self.sites, self.dim, self.dim), dtype=float)

        for site in range(self.sites):
            for j, state in enumerate(self.basis_states):
                if state[site] == 0:
                    continue

                target = list(state)
                target[site] = 0
                i = self._state_to_index[tuple(target)]
                nu = sum(state[:site])
                c[site, i, j] = (-1) ** nu

        c_d = np.transpose(c, axes=(0, 2, 1))
        return c, c_d

    def basis(self) -> list[tuple[tuple[int, ...], np.ndarray]]:
        return list(zip(self.basis_states, self.basis_vectors))

    def state(self, index: int) -> tuple[int, ...]:
        return self.basis_states[index]

    def translate(self, arg: tuple[int, ...] | np.ndarray | int, printer: bool = False):
        """
        Convert between basis-state tuples, basis vectors, and index lookups.

        - tuple -> basis vector
        - ndarray -> sparse list of amplitudes and states
        - int -> state tuple
        """
        if isinstance(arg, tuple):
            return self.basis_vectors[self._state_to_index[arg]]

        if isinstance(arg, int):
            return self.basis_states[arg]

        if isinstance(arg, np.ndarray):
            vec = np.asarray(arg).reshape(-1)
            nonzero = np.where(np.round(vec, 5) != 0)[0]

            components = []
            text_parts = []
            for idx in nonzero:
                amp = np.round(vec[idx], 3)
                components.append([amp, self.basis_states[idx]])

                if np.sign(amp) >= 0:
                    sign = "+"
                else:
                    sign = "-"

                text_parts.append(f"{sign} {abs(amp)}*{self.basis_states[idx]}")

            if printer:
                return " ".join(text_parts).strip()
            return components

        raise TypeError("arg must be tuple, int, or numpy.ndarray")

    def number_operator(self, site: int) -> np.ndarray:
        return self.C_d[site] @ self.C[site]

    def total_number_operator(self) -> np.ndarray:
        op = np.zeros((self.dim, self.dim), dtype=float)
        for x in range(self.sites):
            op += self.number_operator(x)
        return op

    def parity_operator(self) -> np.ndarray:
        """Fermion parity operator P = (-1)^N."""
        diag = []
        for state in self.basis_states:
            diag.append((-1) ** int(sum(state)))
        return np.diag(diag).astype(float)

    def potential(self, V: float, *, site_weighted: bool = False) -> np.ndarray:
        """
        Potential term.

        Canonical default:
            V * sum_x n_x

        Legacy mode (for reproducing old notebook behavior):
            sum_x (x+1)*V*n_x
        """
        p = np.zeros((self.dim, self.dim), dtype=float)
        for x in range(self.sites):
            factor = (x + 1) * V if site_weighted else V
            p += factor * self.number_operator(x)
        return p

    def coupling(self, U: float) -> np.ndarray:
        """Nearest-neighbor pairing term with periodic boundary conditions."""
        cp = np.zeros((self.dim, self.dim), dtype=float)
        for x in range(self.sites):
            xx = (x + 1) % self.sites
            cp += U * ((self.C_d[x] @ self.C_d[xx]) + (self.C[xx] @ self.C[x]))
        return cp

    def translation(self, J: float) -> np.ndarray:
        t = np.zeros((self.dim, self.dim), dtype=float)
        for x in range(self.sites):
            xx = (x + 1) % self.sites
            t += self.C_d[xx] @ self.C[x] + self.C_d[x] @ self.C[xx]
        return -J * t

    def hamiltonian(
        self,
        J: float,
        V: float,
        U: float,
        *,
        site_weighted_potential: bool = False,
    ) -> np.ndarray:
        return (
            self.translation(J)
            + self.potential(V, site_weighted=site_weighted_potential)
            + self.coupling(U)
        )

    def act(self, operator: np.ndarray, vec: np.ndarray) -> np.ndarray:
        return operator @ vec

    def evolve(self, H: np.ndarray, psi0: np.ndarray, t: float) -> np.ndarray:
        return expm(1j * t * H) @ psi0

    def occupations(self, psi: np.ndarray) -> np.ndarray:
        """Return <n_x> for each site x."""
        occ = np.zeros(self.sites, dtype=float)
        for x in range(self.sites):
            occ[x] = float(np.real(np.vdot(psi, self.number_operator(x) @ psi)))
        return occ

    def time_evolution_occupations(
        self,
        H: np.ndarray,
        psi0: np.ndarray,
        times: Iterable[float],
    ) -> np.ndarray:
        """Return a matrix shaped (len(times), sites) of site occupations."""
        series = []
        for t in times:
            psi_t = self.evolve(H, psi0, float(t))
            series.append(self.occupations(psi_t))
        return np.array(series)


def noninteracting_single_particle_energies(
    sites: int, J: float, V: float
) -> np.ndarray:
    """
    Single-particle spectrum for:
        H0 = -J Σ_x (c†_{x+1}c_x + h.c.) + V Σ_x n_x
    """
    m = np.arange(sites, dtype=float)
    k = 2.0 * np.pi * m / float(sites)
    return V - 2.0 * J * np.cos(k)


def noninteracting_many_body_energies(sites: int, J: float, V: float) -> np.ndarray:
    """All 2^N many-body energies as subset sums of single-particle energies."""
    eps = noninteracting_single_particle_energies(sites, J, V)
    energies = []
    for occ in itt.product([0, 1], repeat=sites):
        energies.append(float(np.dot(np.array(occ, dtype=float), eps)))
    return np.array(sorted(energies))
