# Stage 2.1 Scalability Execution

This phase introduces a scalable solver path and benchmarks it against the dense baseline.

## Implemented approach

Primary method:

- Build Hamiltonian directly as sparse matrices in symmetry sectors.
- For interacting (`U != 0`) runs, use fermion-parity sectors (even/odd).
- Extract low-energy states via `scipy.sparse.linalg.eigsh` instead of full diagonalization.

Reference method:

- Dense full Hilbert-space matrix + `numpy.linalg.eigvalsh` (small systems only).

## Why this is the chosen default

1. Preserves exact finite-size model (no mean-field approximation introduced here).
2. Uses a valid conserved quantity (parity) for the interacting model.
3. Reduces working dimension by 2x and avoids full-spectrum cost when only low-energy physics is needed.
4. Matches dense energies on overlapping small-`N` regimes in tests/benchmark.

## New components

- `src/bcs/scalable.py`
  - sparse Hamiltonian builder
  - sector selection helpers
  - sparse ground-state solver
- `tests/test_phase21_scalability.py`
  - sparse-vs-dense matrix equivalence tests
  - sparse-vs-dense ground-energy checks
  - sector dimension and validity checks
- `scripts/benchmark_stage21.py`
  - runtime/accuracy benchmark and report generation

## Generated benchmark output

- `docs/scaling_benchmark.md`
- `docs/figures/scaling_runtime_comparison.png`

