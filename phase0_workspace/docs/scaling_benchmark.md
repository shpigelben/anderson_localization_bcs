# Stage 2.1 Scaling Benchmark

Ground-state energy benchmark for canonical model parameters:
- `J=1.0`, `V=0.4`, `U=1.0`
- Dense method run for `N <= 10`

## Results table

| N | full dim | parity dim | dense time (s) | sparse time (s) | |E0_dense - E0_sparse| |
|---:|---:|---:|---:|---:|---:|
| 8 | 256 | 128 | 0.0102 | 0.0084 | 1.332e-14 |
| 10 | 1024 | 512 | 0.5689 | 0.0286 | 1.421e-14 |
| 12 | 4096 | 2048 | - | 0.1374 | - |
| 14 | 16384 | 8192 | - | 0.6342 | - |

## Figure
![Runtime comparison](figures/scaling_runtime_comparison.png)

## Recommendation
Promote parity-sector sparse (`eigsh`) as the default for interacting runs when only low-energy states are required.
Keep dense full diagonalization as a reference method for small `N` validation.