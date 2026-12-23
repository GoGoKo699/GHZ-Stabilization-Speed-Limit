# Finite-size verification

The [prescribed positive profile](#prescribed-positive-profile) and the [alternating profile](#alternating-profile) use different detectors and physical clocks.

## Alternating profile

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

## Prescribed positive profile

For the [exact positive wall amplitudes](../science/positive-wall.md), run from the root with Python 3, NumPy, SciPy and mpmath. The third script uses only the standard library. Keep Python assertions enabled.

```sh
OPENBLAS_NUM_THREADS=1 python3 verification/check_wall.py
python3 verification/check_precision.py
python3 verification/check_strings.py
```

- [Path and channel](check_wall.py) checks the row swap, multiplier and weighted dissipation on eight even lengths through 128 at four infidelities. It builds local operators independently for 2, 4 and 6 qubits at $`\varepsilon=1/11`$, comparing their path action, drift, stationarity, strength and channel with the proof. It propagates the loss observable backwards to cover all initial states and compares selected forward evolutions with the same observable. The six-qubit maximum infidelity at $`8/\gamma`$ working time is about 0.02515934. The physical time is 36 times the working time.
- [High-precision comparison](check_precision.py) constructs the six path differences by their entries. It subtracts the stationary projector from the exponential and takes the largest eigenvalue of the resulting squared singular-value problem at 65 decimal digits. The alternating and positive signs give 0.000233268789130557 and 0.900937069261 respectively. The positive case is also compared with its commuting spectral expression.
- [String enumeration](check_strings.py) tests every even length from 2 through 16. The 87,380 inputs give a maximum cleanup drift of −2 on marked strings and at most two probes per string capable of placing a new rightmost mark. It checks that return strings follow the specified route and that each effect preserves all mark positions.

The channel checks allow absolute errors up to 2 times ten to the power −10. The path checks use a looser tolerance of 0.000002 for scaled matrix identities at small infidelity. The finite computations use floating-point arithmetic. The all-length guarantee follows from the [analytic argument](../science/positive-wall.md#completing-returns-and-mixing).
