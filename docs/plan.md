# Revitalization Plan: From BCS Validation To Anderson Localization

## Project intent
This plan prioritizes scientific correctness and understanding over speed of completion.
The sequence is:

1. Remove ambiguity in the existing BCS implementation.
2. Reach reliable agreement between analytic and numeric results.
3. Extract real physical insight from verified simulations.
4. Upgrade methods beyond brute-force exact diagonalization.
5. Extend the project to its original target: Anderson localization in disordered lattices.

## Guiding principles

- Theory-first coding: every implemented equation must be documented in `docs/` before coding.
- One canonical implementation: no divergent notebook branches for core logic.
- Test-driven physics: each term/operator gets unit tests before large experiments.
- Reproducibility: fixed environment, deterministic scripts, and saved experiment configs.
- Learning-centered workflow: each stage includes short theory notes + code walkthroughs.

## Stage 0: Foundation and hygiene

### Goals

- Consolidate code into one authoritative module and one set of analysis notebooks.
- Make reruns reproducible.

### Tasks

1. Create a minimal environment spec (`requirements.txt` or `pyproject.toml`).
2. Move reusable physics code from notebook cells into a Python module (inside `code/`).
3. Keep notebooks as analysis/visualization only.
4. Create `tests/` with a first smoke test that imports and builds a tiny (`N=2`) system.
5. Add `docs/model_conventions.md` documenting:
   - basis ordering
   - sign convention for fermionic operators
   - boundary conditions
   - exact Hamiltonian formula used in code

### Exit criteria

- Fresh checkout can run tests and core notebook without manual patching.

## Stage 1: Resolve analytic vs numeric discrepancy (highest priority)

### Goal

Identify and fix the exact source(s) of mismatch between analytic and numeric spectra/eigenstates.

### Tasks

1. Freeze a canonical Hamiltonian definition in one document and one code path.
2. Add operator-level tests:
   - anticommutation relations (`{c_i, c_j^†} = delta_ij`, `{c_i,c_j}=0`)
   - hermiticity where expected
   - matrix dimensions and sparsity sanity checks
3. Add term-isolation tests:
   - `T` only (`U=0, V=0`)
   - `P` only
   - `U` only
4. Add spectrum-comparison tests at small sizes (`N=2,3,4`) against analytic values.
5. Compare not only eigenvalues but also invariant subspaces / quantum numbers (to avoid false mismatches from ordering/degeneracy).
6. If mismatch persists, debug by toggling one convention at a time:
   - basis ordering
   - periodic boundary indexing
   - pairing sign and prefactors
   - constant energy shift (`E0`) handling

### Exit criteria

- Automated tests pass for small systems and explicitly verify agreement to numerical tolerance.

## Stage 2: Extract physics insight from validated simulation

### Goal

Use the now-correct model to produce interpretable physics outputs.

### Tasks

1. Compute and visualize BCS ground state properties:
   - ground-state energy vs parameters (`J`, `U`, `V`)
   - occupation distributions
   - pairing amplitude/order parameter
2. Generate clear visual demonstrations:
   - spectrum and gap behavior
   - time evolution of selected observables
   - parameter sweeps showing superconducting signatures
3. Write `docs/results_bcs.md` with plots + concise interpretation.

### Exit criteria

- A reader can see and understand at least 2-3 robust superconductivity signatures from your numerics.

## Stage 2.1: Improve computational approach (scalability)

### Goal

Move beyond full dense `2^N x 2^N` diagonalization where possible.

### Candidate approaches

1. Symmetry-sector reduction (fixed particle number/parity blocks).
2. Sparse matrix construction + iterative eigensolvers (`scipy.sparse`, `eigsh`).
3. Mean-field/BdG formulation (`2N x 2N`) for larger lattices.
4. Optional advanced route: tensor-network/DMRG tools for 1D.

### Decision process

- Benchmark runtime/memory vs accuracy on the same small systems.
- Promote one approach as primary and document tradeoffs.

### Exit criteria

- At least one method clearly extends feasible system size beyond the current brute-force limit.

## Stage 3: Anderson localization extension (original target)

### Goal

Implement and analyze localization in a disordered lattice model.

### Tasks

1. Implement Anderson Hamiltonian:
   - random on-site disorder `epsilon_i`
   - nearest-neighbor hopping
2. Validate non-interacting case first against known behavior.
3. Compute localization diagnostics:
   - inverse participation ratio (IPR)
   - eigenstate spatial profiles
   - disorder-averaged observables over many seeds
4. Build phase/intensity maps vs disorder strength.
5. Optional extension: explore interplay of disorder with pairing/superconducting terms.

### Exit criteria

- Reproducible numerical evidence of localization trends and a coherent interpretation document.

## Collaboration and learning checkpoints (important)

At the end of each stage, hold a short review with three outputs:

1. What equations are now trusted and why.
2. What code paths are now trusted and why.
3. What remains uncertain.

This keeps the project educational and avoids “implementation for implementation’s sake.”

## Immediate next sprint (recommended)

1. Create environment + module skeleton + `tests/` scaffold.
2. Encode Hamiltonian conventions in writing (`docs/model_conventions.md`).
3. Implement Stage-1 operator tests and small-`N` spectrum checks.
4. Triage and fix the first discrepancy until one minimal coupled case (`U != 0`) matches analytic prediction.
