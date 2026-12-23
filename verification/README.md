# Finite-size verification

[verify.py](verify.py) builds the [four-site reservoir](../science/reservoir.md) directly from local tensor products. It compares that generator with the path, return and drift formulas in the [convergence proof](../science/convergence.md).

## Run the checks

From the repository root, use Python 3 with NumPy and SciPy installed.

```sh
python3 verification/verify.py
```

The run is deterministic. It requires no data files or network access. The reference run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The script stops at the first failed check. Its final line on success is

```text
PASS    87,376 basis strings covered by full-space checks
```

## What the program checks

| System | Computation | Acceptance criterion |
| --- | --- | --- |
| Every even size from 4 through 16 at $`\varepsilon=1/8`$ | Sparse matrices on the full Hilbert space | Support spans at most four sites and the raw per-site cost is at most 25. The Hamiltonian has the specified unary hopping amplitudes. Every jump annihilates the dark ket. Infidelity is at most $`\varepsilon/4`$. |
| Same sizes | All columns on the invariant space $`\mathcal G`$, followed by two full-space Heisenberg drifts | Jumps have the predicted rates and destinations, with no leakage. Both drift matrices are diagonal and satisfy the stated upper bounds. The bright mode has real decay rate $`\gamma/4`$. |
| Four qubits at $`\varepsilon=1/8`$ | Full generator on the 256-dimensional operator space and its matrix exponential | Trace is preserved, the dark projector is stationary, its population is monotone and the bright-to-dark coherence has the predicted complex eigenvalue. After one interval the residual outside $`\mathcal G`$ is at most 0.018 and the infidelity contraction factor on $`\mathcal G`$ is at most 0.53. |
| Seven path sizes through 160 at $`\varepsilon\in\{1/8,0.05,10^{-6}\}`$ | Singular values of the even-to-odd hopping matrix and the scalar return estimates | The smallest positive singular value obeys the analytic lower bound, which is at least $`\gamma`$. Both numerical constants in the previous row follow from the scalar estimates. |

The code uses working units with $`g=\sqrt{\varepsilon/n}`$, $`\gamma=\sqrt{\varepsilon}/n`$ and interval $`T=32/\gamma`$. Dividing the generator by 25 multiplies the physical interval by 25. Site 1 is the most significant bit. The boundary projections fix exterior bits to one on the left and zero on the right.

## Interpreting the channel calculation

Let $`P`$ denote the dark projector, $`Q`$ the projector onto $`\mathcal G`$ and $`\Phi`$ the four-qubit channel over one interval. The code tests the operator inequalities

```math
\Phi^*(I-Q)\preceq 0.018 I,\qquad
Q\Phi^*(I-P)Q\preceq 0.53(Q-P).
```

These inequalities cover coherent superpositions as well as mixtures. The code also evolves a pure superposition with components in the dark state, a bright mode and the complement of $`\mathcal G`$.

In the reference run, the largest eigenvalue of the first effect was below $`10^{-9}`$. The largest eigenvalue of the second left-hand side was about $`6.559\times10^{-4}`$. Across the 21 path calculations the smallest observed ratio $`\sigma_{\min}^+/\gamma`$ was 1.990024.

The generator checks generally allow absolute errors of $`10^{-11}`$ and the channel checks allow $`10^{-9}`$. Roundoff can vary across linear algebra libraries. The finite calculations check the construction and selected estimates. The all-size mixing guarantee follows from the proof.
