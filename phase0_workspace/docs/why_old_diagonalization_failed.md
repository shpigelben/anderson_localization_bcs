# Why The Old `H_diagonal` Comparison Failed

This note explains, in detail, the main issue that likely blocked you for months:
you wrote a mathematically reasonable *formula*, ††but attached it to the *wrong operators* in code.

The short version:

- Your ED Hamiltonian `H_x` was built in **position basis** with site operators `c_x`.
- Your `H_diagonal` formula was written as if it were in a **momentum/Bogoliubov basis** with `c_k` / `gamma_k`.
- In code, you reused `self.basis.C[k]`, which is still a **site operator matrix**, not a momentum operator matrix.
- So you compared spectra of two different objects and expected them to match.

---

## 1. The exact code pattern that caused the issue

From your old notebook (`check eigenvalues.ipynb`), the key part is:

```python
def H_diagonal(self,J,U,V):
    def e(k):
        return (V/2) - J*np.cos((2*np.pi*k)/self.sites)

    def xi(k):
        return np.sqrt( e(k)**2 + U**2 )

    e_0 = 0
    for k in range(self.sites):
        e_0 += (e(k) - xi(k))
    E_0 = e_0*np.identity(self.dim)

    H = np.zeros((self.dim,self.dim))
    for k in range(self.sites):
        H += 2*xi(k)*np.dot(self.basis.C_d[k],self.basis.C[k])

    return H + E_0
```

The subtle problem is the line:		

```python
self.basis.C_d[k], self.basis.C[k]
```

Here `k` is treated as a momentum label in the coefficient `xi(k)`, but as a **site index** in the operator.

---

## 2. Why this is a basis mismatch (the core conceptual error)

You effectively mixed two different meanings of index labels:

1. **Site index** `x`Operators: `c_x`, `c_x^†`Used in real-space Hamiltonian construction.
2. **Momentum index** `k`Operators: `c_k`, `c_k^†`Related to `c_x` by Fourier transform.
3. **Bogoliubov quasiparticle index** `k` (or mode index)
   Operators: `gamma_k`, `gamma_k^†`
   Related to Nambu spinors via Bogoliubov transformation.

≤

But the coefficient `xi(k)` comes from a momentum-space diagonalization argument.

So `xi(k) * C_site[k]^† C_site[k]` is not the same as `xi(k) * c_k^† c_k`.

---

## 3. Why the code looked plausible (and why this trap is common)

It looked natural because:

1. Both site and momentum indices run from `0..N-1`.
2. The same letter `k` is traditionally used in theory notes.
3. The operator arrays are indexed by an integer anyway.

So visually everything “fit,” but mathematically the basis change was never applied.

This is one of the most common failure modes when moving from handwritten derivations to code.

---

## 4. What the correct theory-to-code mapping requires

If you want to use diagonal formulas, you must explicitly perform the transformations they assume.

### Step A: Start with real-space operators

You already had this:

$$
H = -J\sum_x(c^\dagger_{x+1}c_x + h.c.) + V\sum_x n_x + U\sum_x(c^\dagger_x c^\dagger_{x+1} + c_{x+1}c_x)
$$

### Step B: Fourier transform operators

$$
c_k = \frac{1}{\sqrt{N}}\sum_x e^{-ikx} c_x
$$

In code, this means constructing momentum operators from linear combinations of all site operators:

$$
C_k = \sum_x F_{kx} C_x
$$

not by writing `C[k]`.

### Step C: Build Nambu/BdG representation

For superconducting pairing, you work with coupled `k,-k` sectors (or full `2N x 2N` BdG matrix):

$$
H = \frac{1}{2}\Psi^\dagger H_{BdG}\Psi + \text{const}
$$

Then diagonalize `H_BdG` to get quasiparticle energies \(E_k\).

### Step D: Reconstruct many-body energies correctly

$$
E(\{n_k\}) = E_0 + \sum_k n_k E_k,\quad n_k\in\{0,1\}
$$

That is what we now do in `src/bcs/bdg.py`.

---

## 5. A very concrete way to see the mismatch

Your old diagonal-like term:

$$
\sum_{k} 2\xi_k\, C^\dagger[k] C[k]
$$

with `C[k]` as site operator is actually:

$$
\sum_{x} 2\xi_x\, n_x
$$

which is just a site-weighted number term, not a quasiparticle diagonal Hamiltonian.

So it cannot, in general, match the intended analytic diagonal spectrum.

---

## 6. What you should have done then (and what we should do now)

### Correct comparison strategy (now implemented)

1. Build one canonical position-space Hamiltonian.
2. Diagonalize it with exact ED (many-body matrix).
3. Independently compute BdG quasiparticle spectrum from the same model parameters.
4. Reconstruct many-body energies from BdG.
5. Compare sorted energy lists with tolerance.

This is now in your workspace:

- Position-space ED model: `src/bcs/model.py`
- Independent BdG route: `src/bcs/bdg.py`
- Interacting comparison tests: `tests/test_phase1_interacting_bdg.py`

### Why this is the right fix

It guarantees both sides represent the same Hamiltonian in different (but mathematically equivalent) forms.

---

## 7. Additional confusion sources that amplified the problem

Besides basis mismatch, these made debugging harder:

1. Multiple notebook variants with different conventions.
2. Weighted potential in some versions vs uniform potential in analytic formulas.
3. Incomplete momentum-space helper function (`H_k`) that wasn’t fully connected to validation.

So you were not only comparing two methods; you were often comparing two different models.

---

## 8. Practical checklist to avoid this forever

Before comparing “analytic” vs “numeric,” verify:

1. Same Hamiltonian terms and prefactors.
2. Same boundary conditions.
3. Same basis assumptions.
4. Any transformation in derivation is explicitly implemented in code.
5. Global energy shifts are handled consistently.
6. Small-`N` equivalence tests pass automatically.

---

## 9. Bottom line

Your main failure was **not** lack of effort or physics intuition.It was a specific and common translation error:

- **formula in one basis**
- **operators in another basis**
- **same symbols reused as if they meant the same object**

Now that ED-vs-BdG is wired and tested, the foundation is finally solid enough to continue confidently.
