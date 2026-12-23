# How fast can a reservoir select a GHZ phase?

Set a chain evolving once, with all its couplings left on. The reservoir must bring **every** initial state close to the same stationary state. The difficult input is already entangled. It has the wrong relative sign.

## Target and two errors

On an open line of $`n`$ qubits define

```math
|G_\pm\rangle
=\frac{|0^n\rangle\pm |1^n\rangle}{\sqrt{2}},
\qquad P_\pm=|G_\pm\rangle\langle G_\pm|.
```

The stationary state $`\sigma`$ may be mixed. Its infidelity must satisfy

```math
1-\langle G_+|\sigma|G_+\rangle\le\varepsilon .
```

Use $`D(\rho,\sigma)=\|\rho-\sigma\|_1/2`$. The mixing time at tolerance $`\delta`$ is

```math
t_{\mathrm{mix}}(\delta)=\inf\{t\ge0:
\sup_\rho D(T_t(\rho),\sigma)\le\delta\}.
```

The supremum is over all density operators on the chain. Contractivity and stationarity keep the inequality true at all later times. For our optimization we require a unique globally attracting stationary state.

These two errors answer different questions. At mixing time the overlap with $`G_+`$ is at least $`1-\varepsilon-\delta`$. For a pure stationary state with infidelity $`\varepsilon`$, its trace distance from the ideal cat is $`\sqrt{\varepsilon}`$. A more stringent final tolerance can cost additional time.

## What counts as local?

Write $`T_t=e^{t\mathcal L}`$ for the time-independent Markovian evolution, in units with $`\hbar=1`$. Use one physical decomposition

```math
\begin{aligned}
\mathcal L(\rho)&=-i[H,\rho]+\sum_a\mathcal D[L_a](\rho),\\
H&=\sum_X h_X,\qquad h_X=h_X^\dagger,\\
\mathcal D[L](\rho)&=L\rho L^\dagger
-\tfrac12\{L^\dagger L,\rho\}.
\end{aligned}
```

Each Hamiltonian term and each individual jump is supported in an interval of at most $`R`$ consecutive sites. Write $`X_a`$ for the assigned interval of a jump. The maximum local strength in operator norm obeys

```math
J=\max_i\left(
 \sum_{X\ni i}\|h_X\|
 +\sum_{a:\, i\in X_a}\|L_a\|^2
\right)\le 1.
```

The choice of unit fixes the clock. Replacing the budget by $`J_0\gt0`$ divides the optimal time by $`J_0`$ through uniform rescaling of the generator. Terms may depend on position, chain length and accuracy. The reservoir is implicit in the Markovian dynamics. All physical qubits are included in the overlap, with no extra memory, timed gates, observed jump record or postselection.

## Theorem

Let $`\tau_R(n,\varepsilon)`$ be the infimum of $`t_{\mathrm{mix}}(1/4)`$ over the above generators, with value infinity for an empty class. For every fixed $`R\ge4`$, all sufficiently large even $`n`$, and $`0\lt\varepsilon\le 1/8`$,

```math
\boxed{\displaystyle
\tau_R(n,\varepsilon)=\Theta_R\!\left(\frac{n}{\sqrt{\varepsilon}}\right).}
```

The constants are independent of both size and accuracy. There is no lower cutoff on $`\varepsilon`$ as a function of $`n`$.

- The [lower bound](speed-limit.md) applies at every fixed range and also to odd lengths. It uses only locality, the strength bound and stationarity near the desired phase.
- The [reservoir](reservoir.md) uses at most four adjacent sites per term on every even chain of length at least four. Its [convergence proof](convergence.md) gives an upper bound of order $`(n/\sqrt{\varepsilon})\log(1/\delta)`$ for $`0\lt\delta\le 1/4`$.

## Fixing the stationary state in advance

One can also demand the normalized wall amplitudes $`(1,a,\ldots,a,1)`$ with $`a^2=2\varepsilon/[(n-1)(1-\varepsilon)]`$ and $`a\gt0`$. This pure target has exactly the allowed infidelity. The same lower bound therefore applies. The [prescribed-state construction](positive-wall.md) gives $`t_{\rm mix}(1/4)\le5040\,n/\sqrt\varepsilon`$ on every even chain of at least two sites, with range at most four. It changes the Hamiltonian as well as the jumps.

The fixed-tolerance theorem leaves open the optimum with only adjacent two-qubit terms. It also leaves open the best general dependence on shrinking $`\delta`$. A spectral gap alone need not control worst-input trace distance for an arbitrary open-system generator.

[Scientific guide](README.md) · [Prior results](../references/README.md)
