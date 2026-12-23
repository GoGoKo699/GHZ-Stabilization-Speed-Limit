# From propagation bounds to phase selection

The starting point is Martin Kliesch, Christian Gogolin and Jens Eisert, [*Lieb-Robinson bounds and the simulation of time evolution of local observables in lattice systems*](https://arxiv.org/abs/1306.0716v2), version 2, 18 August 2014. The [review PDF](https://arxiv.org/pdf/1306.0716) gives the open-system setting in Sections 2.1–2.3 and the two propagation theorems in Sections 3 and 4.1. These sections are enough for the connection below.

## 1. Translate the clock

The review places the adjoint symbol on the generator acting on states. Here $`\mathcal L`$ acts on states and $`\mathcal L^*`$ acts on observables. In either convention an endpoint test $`E`$ has probability

```math
\mathrm{tr}\big(E\,T_t(\rho)\big)
=\mathrm{tr}\big(T_t^*(E)\rho\big).
```

There is a factor of two to watch in Eq. (5) of the review. A jump $`A`$ there corresponds to $`L=\sqrt{2}A`$ in the [chain model](../science/model.md). For example, a rewrite from a local string $`a`$ to a different string $`b`$ at rate one uses $`L=|b\rangle\langle a|`$ here. Applied to the projector onto $`a`$, the dissipator adds the projector onto $`b`$ and subtracts the original projector.

This rate convention matters for the [physical budget](../science/reservoir.md#strength-and-time-units). Dividing every jump by five and the Hamiltonian by 25 slows all parts of the dynamics by the same factor of 25.

## 2. Cut out the middle

Sections 2.2 and 2.3 describe the observable norm and the interaction graph. On a line, grouping a fixed number of sites into blocks leaves only a bounded number of neighboring groups at each distance. The per-site budget bounds the strength of each group. The review's Theorem 1 controls the influence of a remote term. Theorem 2, Eq. (28), controls the error made by keeping only a neighborhood of the observed sites.

For endpoints separated by a long middle region, keep the left and right thirds. Up to a sufficiently small constant times the chain length, the error in any endpoint event probability is exponentially small in length. The [fixed-cut argument](../science/speed-limit.md#3-ordinary-propagation-and-a-fixed-cut) explains why a single choice of the two retained intervals works throughout the proof.

A subtlety is that separated channels can preserve correlations already present in the input. On a GHZ input, dropping the middle leaves a correlated mixture of two strings. The ends become independent **conditional on which string was chosen**.

## 3. Read the sign through bit errors

On one such branch, suppose the left bit flips with probability $`u`$ and the right with probability $`v`$. For a fixed $`u`$, the probability of disagreement is linear in $`v`$. Its smallest possible value is the smaller of $`u`$ and $`1-u`$. Thus rare disagreements allow either reliable memory or nearly certain reversal. Continuous evolution starting from the identity cannot get to reversal without passing through a time when $`u=1/2`$.

The review supplies the spatial separation. The [two experiments](../science/speed-limit.md#1-two-endpoint-experiments) add stationarity and use this continuity argument. A flip probability of order $`\varepsilon`$ means an amplitude of order $`\sqrt{\varepsilon}`$ in the wrong bit sector. Moving a single phase flip through an isometry therefore changes the output by at most this order. The same interval can be used repeatedly, because the channel contracts trace distance.

When the allowed infidelity is even smaller than the usual propagation error, the [uniform estimate](../science/speed-limit.md#4-a-uniform-probability-estimate) is essential. Interpolate from dynamics that preserve each branch. Both test probabilities are nonnegative and vanish at that starting point. Their first derivatives vanish as well. Evaluating the propagation bound over an extended interval then controls the second derivative at the origin.

## 4. Reverse the question

The lower bound asks how long the incorrect sign can survive. For the upper bound, ask where population removed from an odd wall should go. In the four-qubit example the dark state has amplitudes proportional to $`1,g,1`$ on the three even positions. Landing at the middle position gives probability $`g^2/(2+g^2)`$ of entering the dark state. Returning to the left endpoint gives $`1/(2+g^2)`$. The [local rules](../science/reservoir.md) implement the latter choice using the same qubits.

The [convergence proof](../science/convergence.md) adds the waiting-time and coherence estimates needed for a guarantee from every input. The review's propagation theorems alone do not give a preparation protocol.

[Milestone map](MILESTONES.md) · [Study guide](README.md)
