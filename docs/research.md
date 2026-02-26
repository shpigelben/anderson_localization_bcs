# Research Project Review: BCS Numerical Modeling

## 1. Goal And Execution (Concise Summary)

This project attempts to numerically reproduce a simplified BCS superconductivity model and compare it with analytic diagonalization results.

From the presentation and notebooks, the intended workflow is:

1. Build a finite Fock-space basis for a 1D lattice of `N` sites (`dim = 2^N`, spinless occupancy `0/1` per site).
2. Construct fermionic annihilation/creation operators for each site using sign factors `(-1)^nu`.
3. Assemble Hamiltonian terms:
   - hopping/translation (`T`)
   - number/potential (`P`)
   - pairing/coupling (`U`)
4. Diagonalize the resulting Hamiltonian matrix numerically.
5. Compare numerical spectra to an analytic/diagonal-form expression (`H_diagonal`) and explore time evolution / occupation dynamics.

Implementation is mostly in iterative notebook versions (`siteSystem OOP2` -> `OOP3` -> `OOP4` -> `check eigenvalues`), with `BCS code/BCS code/siteSystem.py` as the cleanest standalone script variant.

## 2. File Relevance And Redundancy

### Most relevant files

| File | Why it matters |
|---|---|
| `BCS presentation (Research Project).pptx` | Best high-level statement of objectives, theory bridge, and final conclusions (especially where the project stopped). |
| `BCS code/BCS code/siteSystem.py` | Most compact reusable code version of basis + operators + Hamiltonian + evolution utilities. |
| `BCS code/BCS code/siteSystem OOP4.ipynb` | Late-stage refactor introducing `Basis` class and explicit numeric-vs-analytic comparison cells. |
| `BCS code/BCS code/check eigenvalues.ipynb` | Most direct notebook focused on spectral comparison and reporting mismatch arrays. |

### Useful but secondary

| File | Role |
|---|---|
| `Literature/*.pdf` | Physics background references; not directly tied into executable code. |
| `BCS code/BCS code/efficiency check.ipynb` | Complexity sanity check showing matrix cost growth with Hilbert space size. |

### Redundant / low-value / archival candidates

| File(s) | Why redundant |
|---|---|
| `BCS code/siteSystem OOP2.ipynb` and `BCS code/BCS code/siteSystem OOP2.ipynb` | Two near-duplicate early demos; both superseded by later OOP3/OOP4 work. |
| `BCS code/siteSystem OOP3.ipynb` and `BCS code/BCS code/siteSystem OOP3.ipynb` | Parallel versions with overlapping class logic and exploratory cells; mostly superseded by OOP4/check-eigenvalues. |
| `BCS code/BCS code/siteSystem new attempt.ipynb` | Incomplete scratch notebook; contains only partial scaffolding and a memory-failure experiment. |
| `BCS code/BCS code/.vscode/settings.json` | Editor-local config, not part of research or code logic. |
| `Open Dirac delta.png.png` | Standalone asset with no evident linkage to execution pipeline. |

## 3. Where The Work Falls Short / What It Fails To Accomplish

### Core scientific shortfall

The project does not complete a consistent validation of the paired/coupled BCS case (`U != 0`).

- Notebook outputs show nontrivial mismatch between numerical and analytic spectra (for example, printed residual arrays with values like `0.081 ... 1.306`, and `H` vs `H_diag` differences in OOP3).
- The presentation explicitly states agreement was achieved for a no-coupling case, but coupling introduced unresolved spectral discrepancy, and further analysis stopped.

### Reproducibility and code-integrity gaps

1. Notebooks contain stale or inconsistent states (stored outputs do not always match currently stored class code).
2. Multiple notebook branches implement slightly different Hamiltonians:
   - `Potential` term changes across versions (site-weighted vs uniform sum over occupations).
   - `Coupling` prefactor placement changes between versions.
3. Some notebooks include errors / interrupted execution (`NameError`, `MemoryError`, interrupted heavy calls), making end-to-end rerun unreliable.
4. No README, no environment/dependency file, no tests, and no scripted experiment runner.

### Computational limitations

The brute-force exact diagonalization approach scales exponentially (`2^N` states).

- Even exploratory benchmarks show steep growth (e.g., matrix multiplication around `2^14` already very slow).
- This prevents meaningful scaling beyond small systems without algorithmic optimization or sparse/sector methods.

### Unfinished technical items

- `H_k` momentum-space implementation appears incomplete.
- `expectationValue` work is introduced but not finished.
- Time-evolution analysis is exploratory and not consolidated into validated scientific conclusions.

## Bottom line

This is a strong undergraduate exploratory effort that successfully built the numerical machinery for a small spinless BCS-like lattice model and partially validated pieces of it.  

It does **not** complete the main coupled-case validation, and the current repo structure (many divergent notebook snapshots) makes it difficult to reproduce a single authoritative result without cleanup and consolidation.
