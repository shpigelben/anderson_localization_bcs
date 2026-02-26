# Discrepancy Root-Cause Diagnosis

This document identifies what caused the old analytic-vs-numeric mismatch.

## Diagnostic setup
- Sites: `N=6`
- Parameters: `J=1.0`, `V=0.35`, `U=0.8`
- Comparison baseline: exact ED (position-space canonical Hamiltonian) vs exact BdG-derived many-body energies.

## Quantitative checks
- Canonical Hamiltonian Hermitian: `True`
- Canonical ED vs BdG max |ΔE|: `6.217e-15`
- Weighted-potential Hamiltonian Hermitian: `True`
- Weighted vs canonical max |ΔE|: `4.174e+00`
- Legacy asymmetric-pairing Hamiltonian Hermitian: `False`
- Legacy asymmetric-pairing ||H - H^†||_F: `2.771e+00`
- Legacy asymmetric-pairing max imaginary eigenvalue magnitude: `1.329e-16`

## Root causes found
1. **Asymmetric pairing prefactor bug**
   - Old form used `U*c†c† + 1*cc` instead of `U*(c†c† + cc)`.
   - For `U != 1` this generally breaks Hermiticity and invalidates physical spectra.

2. **Potential-term convention mismatch**
   - Old numeric code often used weighted potential `Σ (x+1)V n_x`.
   - Analytic comparisons assumed uniform `V Σ n_x`.
   - This changes the model itself, so spectra should not match.

3. **Diagonal-form misuse in earlier notebooks**
   - Old `H_diagonal` style formulas were compared to real-space operators without a fully consistent momentum/Bogoliubov basis mapping in code.
   - This mixed conventions and produced false mismatch signals.

## Conclusion
With canonical position-space Hamiltonian conventions fixed, ED and BdG many-body spectra now match to numerical precision.
This validates the numeric BCS Hamiltonian implementation before moving to Anderson-localization extensions.