# Convergence from every input

**Theorem.** For the [four-site reservoir](reservoir.md), the pure state $`\sigma=|d\rangle\langle d|`$ is the unique stationary state. For even $`n\ge4`$, $`0\lt\varepsilon\le1/8`$ and $`0\lt\delta\lt1`$, the [worst-case mixing time](model.md) in physical units satisfies

```math
t_{\mathrm{mix}}(\delta)\le
\frac{1600\,n}{\sqrt{\varepsilon}}
\left\lceil\frac{\log(2/\delta)}{\log(4/3)}\right\rceil .
```

The proof separates two questions. How long can an arbitrary input stay outside the path and its return states? Once inside, how long can an excitation avoid returning to the endpoint? The first answer comes from the rightmost $`01`$ mark, the second from a damped path Hamiltonian. We use working time $`s`$ throughout the proof, so $`\rho(s)=T_{25s}(\rho(0))`$. Set the block length to $`\tau=32/\gamma`$.

## Getting into the invariant subspace

Let $`P`$ project onto the span $`\mathcal G`$ of the path and return states, and write $`F=I-P`$. The population $`f(s)=\mathrm{tr}(F\rho(s))`$ cannot increase. Indeed, $`H`$ commutes with $`P`$ by Hermiticity and invariance. For each jump $`L`$ one has $`FLP=0`$ and $`[L^\dagger L,P]=0`$. Thus the equation for $`F\rho F`$ is autonomous. Its jump gain uses $`FLF`$ and its loss uses the full $`FL^\dagger LF`$. The trace lost to $`P`$ never returns.

For a string $`a`$, let $`V(a)`$ be the largest bond index containing $`01`$, or zero if there is none. Use the diagonal observable $`W=FVF`$, which assigns zero to all states in $`\mathcal G`$. On the complement every string has a mark. We claim the following operator inequality in working units,

```math
\mathcal L_0^*(W)\le -(1-n\gamma)F .
```

To see why it holds on coherent states, first observe that a Hamiltonian flip with neighbors $`1,0`$ changes neither adjacent bond into or out of $`01`$. It preserves all mark positions and commutes with $`V`$. Thus $`[H,W]=0`$. Each separate jump sends distinct allowed input strings to distinct output strings because their parts outside its fixed input window differ. Consequently $`L^\dagger W L`$ is diagonal. The drift can now be checked on strings.

* At a rightmost mark $`j\ge2`$, the rewrite $`x01b\to01bb`$ puts the new rightmost mark at $`j-1`$. At $`j=1`$, the boundary rule removes it. This gives a decrease of at least one at unit rate, also when the destination is in $`\mathcal G`$.
* A rewrite at an earlier mark can only place a new mark to its left. It cannot increase $`V`$.
* To increase $`V`$, an odd wall jump must create a mark strictly to the right of the old rightmost one. The suffix beginning at site $`j+1`$ consists of ones followed by zeros. It has at most one descending wall. The corresponding jump contributes at most $`n\gamma`$ to the drift.

On $`\mathcal G`$ the drift of $`W`$ is zero by invariance. This proves the inequality. Since $`0\le W\le nF`$, integration and monotonicity give

```math
(1-n\gamma)\tau f(\tau)
\le (1-n\gamma)\int_0^\tau f(s)\,ds
\le n f(0).
```

Using $`n\gamma=\sqrt{\varepsilon}\le1/\sqrt8`$ yields $`f(\tau)\le0.018 f(0)`$. The same estimate applies on every subsequent block.

## Dynamics inside the span

For now let the input be supported on $`\mathcal G`$. Write $`X`$ for its evolving block on $`\mathcal U`$ and $`r_j=\langle R_j|\rho|R_j\rangle`$, with $`r_n=0`$. Let $`P_{\mathrm{odd}}`$ project onto the odd path vertices. The generator for an interval on the path without jumps is

```math
A=-iH|_{\mathcal U}-\frac{\gamma}{2}P_{\mathrm{odd}}.
```

Each odd marking jump has a single source ket in $`\mathcal G`$. Each return jump that acts there also has a single source ket. The Hamiltonian vanishes on return states. These facts give closed equations even if the initial state has coherences between the different sectors. With $`\chi_j=1`$ for odd $`j`$ and zero otherwise, we obtain for $`1\le j\le n-1`$

```math
\begin{aligned}
\dot X &= A X+X A^\dagger+r_1|u_0\rangle\langle u_0|,\\
\dot r_j&=r_{j+1}-r_j+
  \gamma\chi_j\langle u_j|X|u_j\rangle .
\end{aligned}
```

Both $`A`$ and $`A^\dagger`$ annihilate $`|d\rangle`$. The dark probability $`p(s)=\langle d|X(s)|d\rangle`$ therefore satisfies the exact identity

```math
\dot p=r_1/Z.
```

We need a lower bound on completed returns in one block. The first step is to bound how long path population orthogonal to $`|d\rangle`$ can avoid a marking jump.

## Motion before a jump

Order the path basis by even vertices followed by odd vertices. The hopping signs in [the construction](reservoir.md) give

```math
A=\begin{pmatrix}0&-B^\dagger\\ B&-\gamma I/2\end{pmatrix},
\qquad (Bx)_a=z_{a-1}-z_a,\quad 1\le a\le m,
```

where $`z=(g x_0,x_1,\ldots,x_{m-1},g x_m)`$. The kernel of $`B`$ is one-dimensional and gives the dark vector on the even vertices. To solve $`Bx=y`$, set $`z_0=0`$ and $`z_a=-\sum_{b=1}^a y_b`$. Each partial sum has absolute value at most $`\sqrt m\,\|y\|`$. Thus this right inverse has

```math
\|x\|^2\le m(m-1+g^{-2})\,\|y\|^2 .
```

The minimum-norm solution can only be shorter. Every nonzero singular value $`\lambda`$ of $`B`$ consequently satisfies

```math
\lambda\ge\frac{1}{\sqrt{m(m-1+g^{-2})}}
\ge\gamma ,
```

since $`\gamma^2 m(m-1+g^{-2})\le\varepsilon/4+1/2`$. In the corresponding pair of singular vectors the generator and its shifted square are

```math
A_\lambda=\begin{pmatrix}0&-\lambda\\ \lambda&-\gamma/2\end{pmatrix},
\qquad (A_\lambda+\gamma I/4)^2=-\omega^2 I,
```

where $`\omega=\sqrt{\lambda^2-\gamma^2/16}`$. Hence

```math
e^{sA_\lambda}=e^{-\gamma s/4}
\left(I\cos(\omega s)
+(A_\lambda+\gamma I/4)\frac{\sin(\omega s)}{\omega}\right).
```

The bracket has norm at most $`1+(\lambda+\gamma/4)/\omega\le 1+5/\sqrt{15}\lt3`$. The pairs are mutually orthogonal. With $`Q=I_{\mathcal U}-|d\rangle\langle d|`$ denoting the bright subspace projector, this proves

```math
\|e^{sA}Q\|\le3 e^{-\gamma s/4}.
```

This norm estimate controls transient behavior as well as the eigenvalue decay rates.

## Completing a return

Count only first returns by deleting the positive term $`r_1|u_0\rangle\langle u_0|`$ from the equation for $`X`$. Denote the resulting solution, with unchanged initial data, by $`\widetilde X,\widetilde r_j`$. Then

```math
\widetilde X(s)=e^{sA}X(0)e^{sA^\dagger}.
```

Variation of constants in the full equation gives $`X(s)\ge\widetilde X(s)`$. The return equations have nonnegative transition kernels, so $`r_j(s)\ge\widetilde r_j(s)`$ as well. No measurement or conditioning is needed in the physical evolution.

Put $`b_0=\mathrm{tr}(QX(0))`$ and $`a_0=\sum_j r_j(0)`$. The initial infidelity to the dark state is $`1-p(0)=a_0+b_0`$. In the equations with reinjection deleted, the dark probability stays fixed. The rate of loss of the remaining path trace is exactly the total influx to the return states because $`A+A^\dagger=-\gamma P_{\mathrm{odd}}`$. At time $`\tau/2`$ the remaining bright trace is at most

```math
\mathrm{tr}(Q\widetilde X(\tau/2))
\le 9 e^{-\gamma\tau/4} b_0=9e^{-8} b_0 .
```

All population initially on a return string or added there by $`\tau/2`$ has at least another half block to finish. A unit of population injected at $`R_j`$ takes the sum of $`j`$ unit-rate exponential waiting times to reach the endpoint, as follows from the one-way return equations. Its mean is $`j\le n`$. Markov's inequality bounds the fraction still waiting after half a block by $`2n/\tau`$. Superposing the injections gives

```math
\int_0^\tau r_1(s)\,ds
\ge \int_0^\tau \widetilde r_1(s)\,ds
\ge (1-2n/\tau)\big[a_0+(1-9e^{-8})b_0\big].
```

Since $`1/Z\ge16/33`$ and $`2n/\tau\le1/(16\sqrt8)`$, the identity for $`\dot p`$ implies

```math
1-p(\tau)
\le \left(1-\frac{1-2n/\tau-9e^{-8}}{Z}\right)(1-p(0))
\le 0.53(1-p(0)).
```

This bound iterates for all inputs in $`\mathcal G`$. The trace distance to a pure state is bounded above by the square root of its infidelity, giving distance at most $`0.53^{k/2}`$ after $`k`$ blocks.

## Coherent inputs and physical time

Start now from any state. After $`k\ge1`$ blocks the population outside $`\mathcal G`$ is at most $`0.018^k`$. At this time compare the state with its normalized projection $`P\rho P/\mathrm{tr}(P\rho)`$. Their trace distance is at most $`\sqrt{f(k\tau)}`$. Indeed, projecting a purification and normalizing gives overlap $`\sqrt{1-f(k\tau)}`$ with the original purification, and partial trace contracts trace distance. This estimate includes all coherences across the projection.

Evolve both states for another $`k`$ blocks. Contractivity and the bound within $`\mathcal G`$ give

```math
\frac12\|T_{50k\tau}(\rho(0))-\sigma\|_1
\le 0.018^{k/2}+0.53^{k/2}
\le 2(3/4)^k .
```

Using $`50\tau=1600/\gamma`$ proves the claimed time. Contractivity against the stationary state extends the guarantee to every later time. The bound tends to zero for every input, which proves uniqueness. At tolerance $`1/4`$ one may take $`k=8`$. This gives the upper bound matching the [local speed limit](speed-limit.md) in its dependence on length and stationary infidelity.

## A slow coherence for this reservoir

The logarithmic dependence on a small trace tolerance can be checked directly here. Choose a normalized eigenvector $`|v\rangle`$ in one bright block, with $`A|v\rangle=(-\gamma/4+i\omega)|v\rangle`$. Every jump annihilates $`|d\rangle`$. The full generator in working units therefore acts on $`|v\rangle\langle d|`$ by the same eigenvalue. The two pure inputs with kets $`(|d\rangle\pm|v\rangle)/\sqrt2`$ have output trace distance $`e^{-\gamma s/4}`$ from each other. Their difference consists exactly of this coherence and its adjoint.

If both outputs are within $`\delta\lt1/2`$ of stationarity, the triangle inequality requires physical time at least $`(100/\gamma)\log(1/(2\delta))`$. This argument uses the explicit bright modes of the four-site reservoir. Whether a logarithmic factor is necessary for other generators lies outside the fixed-tolerance speed limit.
