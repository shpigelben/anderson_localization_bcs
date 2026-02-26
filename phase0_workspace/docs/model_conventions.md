# Model Conventions (Canonical for Stage 1+)

This document freezes the model definitions used by `src/bcs/model.py` so analysis and tests share one authoritative convention.

## Hilbert space and basis

- Spinless fermions on a 1D periodic lattice with `N` sites.
- Occupation basis states are tuples of 0/1 with length `N`.
- Basis ordering is sorted by total particle number (`sum(state)`), matching legacy behavior.
- Hilbert-space dimension is `2^N`.

## Fermionic operators

- Site annihilation operator: `c_x`
- Site creation operator: `c_x^†`
- Constructed to satisfy canonical anticommutation:
  - `{c_i, c_j^†} = delta_ij`
  - `{c_i, c_j} = 0`
- Jordan-Wigner sign convention in occupation basis:
  - action includes `(-1)^nu`, where `nu` is the number of occupied sites to the left of `x`.

## Boundary conditions

- Periodic boundary conditions (PBC): `x+1` is taken modulo `N`.

## Canonical Hamiltonian used in tests and phase-2 analysis

`H = T + P + U_term`, with:

- `T = -J * Σ_x (c_{x+1}^† c_x + c_x^† c_{x+1})`
- `P = V * Σ_x n_x`, where `n_x = c_x^† c_x`
- `U_term = U * Σ_x (c_x^† c_{x+1}^† + c_{x+1} c_x)`

Important notes:

- `P` is **uniform** in the canonical model.
- A compatibility mode exists for legacy weighted potential (`(x+1)*V`), but it is **not** used by Stage-1/2 validation.

## Analytic benchmark used in Stage 1

For the non-interacting limit (`U = 0`):

- Single-particle energies under PBC:
  - `epsilon_k = V - 2J cos(2*pi*k/N)`, `k = 0,...,N-1`
- Many-body energies are all subset sums of `{epsilon_k}` (size `2^N`).
- Stage-1 tests compare sorted numeric eigenspectra to these analytic many-body energies for `N = 2, 3, 4`.

