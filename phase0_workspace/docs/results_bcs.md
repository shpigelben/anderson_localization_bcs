# Stage 2 Results: Initial BCS Numerical Insights

This report was generated from `scripts/generate_phase2_results.py` 
using the canonical model in `src/bcs/model.py`.

## Run configuration
- Sites: `6`
- Fixed parameters: `J=1.0`, `V=0.4`
- Sweep: `U in [0.00, 1.60]` with 17 points

## Key observations
1. Ground-state energy decreases from `-2.800000` to `-6.740324` as `U` increases.
2. The many-body gap reaches its minimum `0.600000` at `U=0.00`.
3. The pairing indicator magnitude is maximal `-3.238805` at `U=1.60`.
4. Real-time occupation dynamics show coherent redistribution from a localized initial occupation pattern.

## Figures
![Ground-state energy](figures/ground_state_energy_vs_u.png)
![Spectral gap](figures/spectral_gap_vs_u.png)
![Pairing and occupation](figures/pairing_and_occupation_vs_u.png)
![Occupation dynamics](figures/occupation_dynamics_heatmap.png)

## Notes
- These are finite-size (`N=6`) exact-diagonalization results.
- They provide baseline physical trends before larger-system or alternative-method scaling work.