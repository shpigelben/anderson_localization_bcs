# Phase 0 Workspace

This folder is an isolated Stage-0 workspace for revitalizing the BCS project.

## Run tests

From repository root:

```bash
source .venv/bin/activate
python -m pytest phase0_workspace/tests -q
```

Or from inside this folder:

```bash
source ../.venv/bin/activate
python -m pytest -q
```

## Notes

- Core package code lives in `src/bcs`.
- Tests expect a `src/` layout and are wired via `tests/conftest.py`.
- Running a test file directly with `python tests/test_smoke.py` only imports it; it does not execute pytest test discovery.

## Stage 2 output generation

```bash
source ../.venv/bin/activate
python scripts/generate_phase2_results.py
```

Outputs:

- `docs/results_bcs.md`
- `docs/figures/*.png`

## Stage 2.1 benchmark generation

```bash
source ../.venv/bin/activate
python scripts/benchmark_stage21.py
```

Outputs:

- `docs/scaling_benchmark.md`
- `docs/figures/scaling_runtime_comparison.png`

## Discrepancy diagnosis report

```bash
source ../.venv/bin/activate
python scripts/diagnose_discrepancy.py
```

Output:

- `docs/discrepancy_root_cause.md`

## Basis-mismatch deep dive

Detailed pedagogical explanation of the old `H_diagonal` mismatch:

- `docs/why_old_diagonalization_failed.md`
