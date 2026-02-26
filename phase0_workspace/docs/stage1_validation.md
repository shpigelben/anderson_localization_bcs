# Stage 1 Validation Summary

Stage 1 focused on resolving analytic-vs-numeric mismatch at the model-definition level and enforcing those assumptions via automated tests.

## What was locked

- Canonical model conventions are documented in `docs/model_conventions.md`.
- Canonical Hamiltonian now uses:
  - uniform potential: `V * Σ_x n_x`
  - symmetric pairing prefactor: `U * Σ_x (c_x^† c_{x+1}^† + c_{x+1} c_x)`
- Legacy weighted-potential behavior is preserved only as an explicit optional mode.

## Validation implemented

Tests are in:

- `tests/test_smoke.py`
- `tests/test_phase1_validation.py`

Checks include:

1. Operator dimensions and construction smoke tests (`N=2`).
2. Canonical anticommutation algebra.
3. Hermiticity of `T`, `P`, and `U` terms.
4. Term-isolation checks for translation, potential, and coupling.
5. Commutation with conserved quantities:
   - `[T, N_total] = 0`
   - `[P, N_total] = 0`
   - `[U_term, parity] = 0`
6. Analytic-vs-numeric spectral agreement in the non-interacting limit (`U=0`) for `N=2,3,4` using many-body subset-sum energies from
   `epsilon_k = V - 2J cos(2*pi*k/N)`.
7. Interacting (`U != 0`) spectral agreement between:
   - exact ED in position-space basis
   - independent BdG-derived many-body spectrum
   for small sizes (`N=4,6`).

## Current status

- Full Stage-1 test suite passes:
  - `17 passed`

## Status conclusion

- The discrepancy has been resolved for the quadratic interacting model used here:
  position-space ED and BdG analytics now match to numerical precision.
