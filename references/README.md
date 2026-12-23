# What is inherited and what changes

## The exact-state obstruction and its approximate form

[Ticozzi and Viola](https://arxiv.org/abs/1304.4270), Section VI, show why a fixed interaction neighborhood cannot globally stabilize an exact GHZ phase on arbitrarily large registers. The two uniform strings survive as separate stationary states in the exact case considered here. Their conditional preparation result imposes a restriction on the initial state. Here even the orthogonal GHZ phase must converge.

[Johnson, Ticozzi and Viola](https://arxiv.org/abs/1506.07756), Section 5.4.3 and Remark 8, describe a four-qubit mixed-state family approaching GHZ. [Martin and Sarlette](https://arxiv.org/abs/2306.05070) develop scalable approximate stabilization with auxiliary clock systems or extra levels. Remark 1 of the author preprint discusses the challenge of using only the data qubits. The present theorem charges every site to the target and addresses the speed of attraction in that setting.

## Propagation and relaxation

The local propagation input comes from [Barthel and Kliesch](https://arxiv.org/abs/1111.4210), Theorems 1 and 2. The supplementary [propagation review](https://arxiv.org/abs/1306.0716v2) gives the Heisenberg-picture framework in Sections 2–4.1. An ordinary propagation bound gives an exponentially small **absolute** error. The [speed-limit proof](../science/speed-limit.md) uses the two uniform inputs, positivity and a local interpolation to bound the specific probability error even below that scale.

[Pocklington and Clerk](https://arxiv.org/abs/2404.03625), Eq. (6), study the relation between relaxation and entanglement of pure stationary states for jumps that are sums of operators on opposite sides of a bipartition. Here jumps may act jointly across a cut, the stationary state may be mixed, and GHZ has Schmidt rank two even across a balanced cut. The relevant resource is distance along the chain.

The principal-eigenvector balance used when centering the jumps is a known stationary population identity. See the [derivation and attribution in Dissipative Locality and Accuracy](https://github.com/GoGoKo699/Dissipative-Locality-Accuracy/blob/4930245a31b786b36f4c51ff92e637fa95e628bf/science/converse.md). With unrestricted coherent control, the local marginal obstruction vanishes for GHZ on neighborhoods of two or more qubits. The present argument also limits the Hamiltonian range and strength.

## The domain-wall construction

[Verstraete, Wolf and Cirac](https://arxiv.org/abs/0803.1447) use unary clock propagation in dissipative computation. In our reservoir the strings along the path are configurations of the output qubits themselves.

The closest construction is [Local GHZ Stabilization](https://github.com/GoGoKo699/Local-GHZ-Stabilization/tree/f986230ee1bf046e4085e5c0ddca48406f694749). Its [alternating state](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/f986230ee1bf046e4085e5c0ddca48406f694749/science/model.md) and [convergence argument](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/f986230ee1bf046e4085e5c0ddca48406f694749/science/convergence.md) supply the weak endpoint couplings, vanishing odd amplitudes and reduction to damped two-dimensional blocks. Local phase conventions change the signs along the path. The adjacent-pair design gives a sufficient time of order $`n\log n+n^2\varepsilon^{-3/2}`$ at fixed tolerance. That estimate leaves room for faster two-body schemes.

Our [return dynamics](../science/reservoir.md) spend extra interaction range to bring detected population to an endpoint with constant overlap. The [convergence argument](../science/convergence.md) controls the rightmost mark, coherent inputs and the probability of completing a return. This provides the matching upper bound at range four.

## Prescribing every wall amplitude

The [positive wall reservoir](../science/positive-wall.md) keeps the [ground-path amplitudes](https://github.com/GoGoKo699/GHZ-Ground-State-Gap/blob/889d03c2cd1b693f83fe09038b719a01c2144446/science/ground-path.md). The [signed path estimate](https://github.com/GoGoKo699/GHZ-Ground-State-Gap/blob/79291654c1efd84b4df68f71728680da3f53ac6b/science/signed-path.md) provides a contraction before a jump. Here paired local differences, two-site return steps and a drift bound for coherent inputs turn it into a mixing guarantee. The [interval jump obstruction](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/a1c3bd19a85dcf0df26ba5bebede6d256f358795/science/interval-jumps.md) holds when the positive path Hamiltonian is retained and each jump annihilates the stationary ket. This gives a controlled comparison for the same normalized profile.

Two earlier results have distinct hypotheses.

- The [prescribed positive wall profile](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/f986230ee1bf046e4085e5c0ddca48406f694749/science/boundary-mixing.md) fixes both a Hamiltonian and target. Its restriction to individually dark adjacent-pair jumps forces boundary dissipation. The positive wall construction here keeps that target while changing the generator.
- [GHZ Ground-State Gap](https://github.com/GoGoKo699/GHZ-Ground-State-Gap/blob/889d03c2cd1b693f83fe09038b719a01c2144446/science/bound.md) bounds a Hamiltonian gap relative to its spectral width. The dynamical quantity here is worst-input trace mixing under a local strength budget.

## Open-system background

[Rivas and Huelga, *Open Quantum Systems: An Introduction*](https://arxiv.org/abs/1104.5242v2), §§2.1–2.3, 4.2–4.3 and 5.2, supply the semigroup, norm and generator conventions. The [learning bridge](../learning/BRIDGE.md) connects Theorems 4.4 and 5.1 to trace-distance contraction and local transition rates.

[Bibliography](references.bib) · [Scientific guide](../science/README.md)
