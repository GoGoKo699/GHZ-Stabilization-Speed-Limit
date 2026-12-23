# A four-site reservoir for the plus phase

The two uniform strings are the endpoints of a path of domain walls. Coherent motion on this path has a zero mode with large, equal amplitudes at the endpoints. Dissipation detects odd wall positions, which have zero amplitude in that mode. The key to the rate is where the detected population goes. Local jumps carry it all the way back to the all-zero endpoint, where its overlap probability with the desired mode is close to one half.

The alternating dark state and the path analysis build on [GoGoKo699/Local-GHZ-Stabilization](../references/README.md). The return to an endpoint uses interactions on up to four consecutive sites. The [mixing proof](convergence.md) uses this return probability and covers initial states outside the path.

## Local terms

Take $`n=2m\ge 4`$ and $`0\lt\varepsilon\le 1/8`$. First work in units in which each step of the return takes mean time one. Set

```math
g=\sqrt{\varepsilon/n},\qquad
\gamma=\frac{\sqrt{\varepsilon}}{n},\qquad
w_1=w_n=g,\qquad w_2=\cdots=w_{n-1}=1.
```

Write $`N_j=|1\rangle\langle1|_j`$ for the bit-one projector. Use the constants $`N_j=I`$ to the left of the chain and $`N_j=0`$ to the right. These are boundary conventions requiring no extra qubits. With $`Y|0\rangle=i|1\rangle`$ and $`Y|1\rangle=-i|0\rangle`$, use the Hamiltonian

```math
H=\sum_{j=1}^n w_j Y_j N_{j-1}(I-N_{j+1})
             (N_{j-2}-N_{j+2}).
```

Expand the final difference. The two summands at $`j`$ are supported in $`[j-2,j+1]`$ and $`[j-1,j+2]`$, respectively, intersected with the chain. Each is Hermitian. A flip requires immediate neighbors $`1,0`$ and unequal outer bits. The outer bits can occur in either order.

Call an occurrence of $`01`$ a **mark**. Each rewrite $`a\to b`$ at rate $`r`$ denotes a separate jump $`\sqrt r\,|b\rangle\langle a|`$ on its window, tensored with identity elsewhere. The bond index $`j`$ labels sites $`j,j+1`$. Apply the boundary conventions to strings too. Discard incompatible input patterns and omit the unchanged exterior bits in every remaining operator.

| Action | Bonds | Window | Rewrite | Rate |
| --- | --- | --- | --- | --- |
| Mark an odd wall | odd $`1\le j\le n-1`$ | $`j-1,\ldots,j+2`$ | $`1100\to1010`$ | $`\gamma`$ |
| Move a mark left | $`2\le j\le n-1`$ | $`j-1,\ldots,j+2`$ | $`x01b\to01bb`$ | $`1`$ |
| Remove a mark at the left edge | $`j=1`$ | $`1,2,3`$ | $`01b\to bbb`$ | $`1`$ |

Use distinct jumps for every bond and every allowed choice of $`x,b\in\{0,1\}`$. For example, at the right edge only $`b=0`$ is allowed, so the second rule acts as $`x01\to010`$. At the left edge the first rule is $`100\to010`$. Separating input patterns makes each jump's squared amplitude operator diagonal and lets the convergence proof control coherent inputs.

## Strength and time units

At any site the two families of Hamiltonian terms contribute at most eight to the sum of operator norms. Each family has at most four windows covering that site and each term has norm at most one. The last two rows of the table together contribute at most sixteen to the sum of squared jump norms, since at most four bond windows cover the site and each carries at most four such jumps. At most two odd bond windows contribute another $`2\gamma`$. The total is bounded by $`24+2\gamma\le25`$.

Let $`\mathcal L_0`$ denote the state generator built from the terms above using the [model conventions](model.md). The physical generator uses $`H/25`$ and divides each jump by five. This gives the per-site budget $`J\le 1`$ and the time conversion

```math
\mathcal L=\mathcal L_0/25,\qquad T_{25s}=e^{s\mathcal L_0}.
```

All coefficients are fixed in time. There are only linearly many terms. The rewrites describe the dissipators directly, so no detection record or feedback is required.

## Stationary state on the path

Write $`|u_j\rangle=|1^j0^{n-j}\rangle`$ for $`0\le j\le n`$, and let $`\mathcal U`$ be their span. These are exactly the computational strings without a substring $`01`$. On a path string only the last one and the first zero can flip. The two outer bits are then $`1,0`$, including at the boundaries. Omitting terms beyond the endpoints gives

```math
H|u_j\rangle
=i w_{j+1}|u_{j+1}\rangle-i w_j|u_{j-1}\rangle .
```

The amplitudes arriving at odd position $`2a-1`$ cancel when the neighboring even amplitudes obey $`w_{2a-1}c_{2a-2}=w_{2a}c_{2a}`$. Setting the endpoint amplitudes to one yields the normalized ket

```math
\begin{aligned}
Z&=2+(m-1)g^2,\\
|d\rangle&=\frac{1}{\sqrt Z}
\left(|u_0\rangle+g\sum_{a=1}^{m-1}|u_{2a}\rangle
       +|u_n\rangle\right).
\end{aligned}
```

Thus $`H|d\rangle=0`$. Every jump annihilates this ket. The first rule on the path requires an odd wall and the other two require a mark. Hence $`\sigma=|d\rangle\langle d|`$ is stationary. The relative sign is fixed by the hopping convention. With the GHZ kets of the [model](model.md),

```math
\langle G_-|d\rangle=0,\qquad
1-\langle G_+|\sigma|G_+\rangle
=\frac{(m-1)g^2}{Z}\le\frac{\varepsilon}{4}.
```

This accuracy concerns infidelity. The trace distance to the pure GHZ target is the square root of that infidelity. The mixing tolerance measures distance to $`\sigma`$.

## The return to the endpoint

For every $`1\le j\le n-1`$ put

```math
|R_j\rangle=|1^{j-1}01\,0^{n-j-1}\rangle .
```

An odd wall at $`u_j`$ can only jump to $`R_j`$. On $`R_j`$ the two possible flips with neighbors $`1,0`$ are at $`j-1`$ and $`j+2`$, when present. Their outer bits are respectively $`1,1`$ and $`0,0`$, so both amplitudes vanish. The two possible descending walls also fail the pattern $`1100`$. The only remaining transition moves the single mark one step toward the left, from $`R_j`$ to $`R_{j-1}`$ for $`j\ge2`$, or from $`R_1`$ to $`u_0`$. Consequently, a return from $`R_j`$ takes $`j`$ successive unit-rate steps in working time. Its destination has dark probability $`1/Z\ge16/33`$.

For four qubits, the dark amplitudes on $`0000,1100,1111`$ are proportional to $`1,g,1`$. Starting from the wall at bond three, the first jump has rate $`\gamma`$ and the remaining three have rate one,

```math
1110\to1101\to1010\to0100\to0000.
```

This example also tests the outer controls. Replacing $`N_{j-2}-N_{j+2}`$ by the identity leaves motion on the path unchanged but allows site two of $`1101`$ to flip, producing $`1001`$. The deterministic sequence of return states would then fail.

The span $`\mathcal G`$ of $`\mathcal U`$ and all $`|R_j\rangle`$ is invariant under the Hamiltonian, the jumps and their diagonal rate operators. [Convergence from every input](convergence.md) first bounds the population outside this span and then estimates how fast repeated returns populate the dark state.
