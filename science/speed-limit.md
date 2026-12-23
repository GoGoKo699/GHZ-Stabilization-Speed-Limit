# Why the opposite GHZ phase survives

**Theorem.** In the [chain model](model.md) with $`J\le 1`$, suppose $`\sigma`$ is stationary and $`\mathrm{tr}(P_+\sigma)\ge 1-\varepsilon`$. For all sufficiently large $`n`$ and every $`0\lt\varepsilon\le 1/8`$,

```math
t_{\mathrm{mix}}(1/4)\ \ge\ c_R\,n/\sqrt{\varepsilon}.
```

The constants depend only on the maximum span $`R`$. At zero infidelity both uniform product states are stationary, so uniqueness is impossible. The [reservoir construction](reservoir.md) gives a matching time scale on even chains at fixed range.

The key is to follow the **wrong phase** $`G_-`$. For a time proportional to the chain length, the ends cannot communicate appreciably. Yet on input $`G_+`$ their measured bits must agree with high probability. This forces each end to remember the input bit on both uniform branches. A phase flip on one end can then be moved through the channel with small error.

## 1. Two endpoint experiments

Write $`q=\sqrt{\varepsilon}`$, $`b_s=|s^n\rangle`$ and $`\rho_s=|b_s\rangle\langle b_s|`$ for $`s=0,1`$. We use two events.

| Input | Event | Projector |
| --- | --- | --- |
| $`P_+`$ | The end bits disagree | $`M=(I-Z_1 Z_n)/2`$ |
| $`\rho_s`$ | The left bit differs from $`s`$ | $`E_s=(I-(-1)^s Z_1)/2`$ |

At every time the infidelity of $`T_t(P_+)`$ with $`G_+`$ is at most $`4q^2`$. To see this, purify $`\sigma`$ and project the system onto $`G_+`$, then normalize. The projected ket purifies $`P_+`$ and has pure-state trace distance at most $`q`$ from the original, since the projection succeeds with probability at least $`1-q^2`$. Apply the same isometric dilation of $`T_t`$ to both kets. Their distance stays unchanged and the first output still purifies $`\sigma`$. Projecting that output onto $`G_+`$ and normalizing costs at most another $`q`$. Thus the second output is within $`2q`$ of a purification of $`P_+`$. Its squared overlap with that purification is at least $`1-4q^2`$, which lower bounds its probability of passing the system test $`P_+`$. Since $`M\le I-P_+`$,

```math
\mathrm{tr}\big(M T_t(P_+)\big)\le 4q^2.
```

Keep only generator terms confined to either of the two end intervals of length $`\lfloor n/3\rfloor`$. Denote this cut evolution by $`\widehat T_t`$. We will prove in Sections 3 and 4 that one can choose a local decomposition for this cut such that, for both rows $`(\rho,E)`$ of the table and $`0\le t\le an`$,

```math
\left|\mathrm{tr}\big(E(T_t-\widehat T_t)(\rho)\big)\right|
\le C q^2.
```

Call this estimate (1). Here and below $`a\gt 0`$ is sufficiently small and $`C`$ may change between bounds. The choice of decomposition is fixed throughout this time interval.

Tracing out the untouched middle turns $`P_+`$ into a fair mixture of the two uniform branches on the ends. Conditional on branch $`s`$, the cut dynamics acts independently at the ends. If $`u_s,v_s`$ are the corresponding left and right flip probabilities, the disagreement probability is

```math
u_s(1-v_s)+v_s(1-u_s)\ge\min(u_s,1-u_s).
```

The average over branches is at most $`(4+C)q^2`$ by (1). Each branch contributes a nonnegative probability, so each minimum is at most $`2(4+C)q^2`$. For small enough $`q`$ this is strictly below $`1/2`$. Continuity from $`u_s(0)=0`$ keeps $`u_s`$ on the small side for the whole interval. Applying (1) to the second row gives

```math
p_s(t):=\mathrm{tr}\big(E_s T_t(\rho_s)\big)\le Cq^2.
```

## 2. From a bit error to a phase error

Take a Stinespring isometry $`V`$ for $`T_t`$, with $`Z_1`$ acting on the system output. This dilation is only a representation of the channel. By the definition of $`E_s`$,

```math
\|Z_1 V b_s-(-1)^s V b_s\|=2\sqrt{p_s(t)}.
```

Adding the two branch estimates gives $`\|V G_- - Z_1 V G_+\|\le Cq`$. Trace distance between pure states is at most the norm distance between their kets, and tracing out the environment contracts it. Using $`Z_{1}P_{+} Z_{1}=P_{-}`$ and the purification argument above gives

```math
\begin{aligned}
D(T_t(P_-),P_-)
&\le Cq + D(T_t(P_+),P_+)\\
&\le C_0 q.
\end{aligned}
```

At time $`k an`$ the distance from $`P_-`$ is at most $`k C_0 q`$ by the semigroup law and trace-distance contraction. But $`D(P_-,\sigma)\ge 1-\varepsilon`$ by measuring $`P_-`$. Taking $`k=\lfloor 1/(4C_0 q)\rfloor`$ leaves distance greater than $`1/4`$ from stationarity and proves the theorem for sufficiently small $`q`$.

**The remaining range of errors.** When $`q`$ is bounded below by a positive constant, it suffices to show a linear time bound. Start from $`\rho_0`$. At time $`an`$ the four endpoint probabilities $`p_{ij}`$ are each within $`O(e^{-bn})`$ of a product distribution by Section 3. For the full output $`\omega`$, positivity of the two-dimensional principal submatrix on the uniform strings gives

```math
\mathrm{tr}(P_+\omega)
\le \tfrac12\big(\sqrt{p_{00}}+\sqrt{p_{11}}\big)^2
\le \tfrac12+o(1).
```

The last inequality uses Cauchy–Schwarz for the two marginal square-root vectors of the product distribution and continuity of the square root. Distance at most $`1/4`$ from $`\sigma`$ would instead require overlap at least $`1-\varepsilon-1/4\ge5/8`$.

## 3. Ordinary propagation and a fixed cut

For any fixed range and bounded local strength the usual quasi-locality bound gives, for endpoint observables $`A`$ of norm at most one,

```math
\|T_t^*(A)-\widehat T_t^*(A)\|
\le C e^{-bn},\qquad 0\le t\le an.
```

Call this estimate (2). See [Barthel and Kliesch, Theorem 2](https://arxiv.org/abs/1111.4210) and the [references](../references/README.md). To check the hypotheses, partition each third into blocks of length between the maximum span and twice that span, merging a short remainder. Group terms on the same block or neighboring block pair. Each block meets a bounded number of groups. Each group has bounded induced norm, since the commutator and dissipator norms are bounded by $`2\|h\|`$ and $`2\|L\|^2`$, respectively. The number of groups per distance shell is bounded on the line.

For clarity, the precise cut in (2) follows directly from the same paper's Theorem 1. Duhamel's formula applies the omitted terms to the cut evolution of $`A`$. Terms entirely in the middle annihilate it. Only two boundary groups remain, each a distance $`\Omega(n)`$ in blocks from the endpoint support. Theorem 1 bounds their contributions by $`C e^{vt-c n}`$, and the outer full evolution is contractive. Integrating and choosing $`a`$ small gives (2). This argument keeps the designated supports fixed even if some coefficients vanish.

For $`q\ge n^{-10}`$, (2) already implies (1). For smaller $`q`$ the absolute error in (2) could exceed the probability we need to bound.

## 4. A uniform probability estimate

We construct a nearby generator whose local terms each preserve the uniform branches. Then we vary the generator along a real parameter. Both event probabilities vanish to second order at the branch-preserving end. This supplies the factor $`q^2`$ missing from (2).

### Center the jumps

Let $`\phi`$ be a unit eigenket of $`\sigma`$ with largest eigenvalue $`\lambda\ge1-q^2`$. Choose its phase so that $`\|\phi-G_+\|=O(q)`$, which follows from $`\lambda(1-|\langle\phi|G_+\rangle|^2)\le q^2`$. For each jump set

```math
c_j=\langle\phi|L_j|\phi\rangle,\qquad K_j=L_j-c_j I.
```

Add $`i(c_j^* L_j-c_j L_j^\dagger)/2`$ to the Hamiltonian for each jump and call the result $`H`$. Expansion of the dissipator shows that this leaves the generator $`\mathcal L`$ unchanged. The strength remains bounded by a constant.

Write $`\tau=\sigma-\lambda|\phi\rangle\langle\phi|`$. Taking the $`\phi`$ diagonal entry of $`\mathcal L(\sigma)=0`$ and using $`\tau\phi=0`$ gives

```math
\begin{aligned}
\lambda\sum_j\|K_j\phi\|^2
&=\sum_j\langle\phi|L_j\tau L_j^\dagger|\phi\rangle\\
&\le (1-\lambda)\sum_j\|L_j\|^2
=O(nq^2).
\end{aligned}
```

Replacing $`\phi`$ by $`G_+`$ retains this bound since $`\sum_j\|K_j\|^2=O(n)`$. The images of the two branches under any one local jump are orthogonal outside its support. Consequently $`\sum_{j,s}\|K_j b_s\|^2=O(nq^2)`$. Let $`Q_j`$ project on the two uniform strings on the jump support. Put

```math
K_j^0=K_j(I-Q_j),\qquad \Delta K_j=K_j Q_j.
```

Then $`K_j^0 b_s=0`$ and $`\sum_j\|\Delta K_j\|^2=O(nq^2)`$ by the bound on the two columns.

### Preserve cancellations in the Hamiltonian

Stationarity and $`\|\mathcal L\|_{1\to1}=O(n)`$ imply $`\|\mathcal L(P_+)\|_1=O(nq)`$. The centered dissipators on $`P_+`$ have summed trace norms at most $`2\sum_j\|K_j\|\|K_j G_+\|=O(nq)`$ by Cauchy–Schwarz. Hence

```math
\|(I-P_+)H G_+\|\le\|[H,P_+]\|_1=O(nq).
```

Each local term flips at most $`R`$ bits. For $`n\gt 2R`$ the two resulting Hamming balls are disjoint. Thus for any nonempty flip set $`S`$ within a term, the amplitude $`d_{s,S}=\langle b_s^S|H|b_s\rangle`$ is $`O(nq)`$, where $`b_s^S`$ denotes the flipped string. At $`q=0`$ these amplitudes vanish and both branches are stationary, as claimed.

Write $`H=\sum_X h_X`$. Individual terms can have large flip amplitudes that cancel in the sum. Choose for each $`S`$ a single site $`a(S)`$ immediately outside its smallest containing interval, within the chain. Define

```math
B_{s,S}=(|s\rangle\langle s|)_{a(S)}
\prod_{i\in S}(|1-s\rangle\langle s|)_i.
```

For every nonempty $`S\subseteq X`$ and both $`s`$, subtract from $`h_X`$ the operator $`\langle b_s^S|h_X|b_s\rangle B_{s,S}`$ and its adjoint. The anchor site prevents action on the other branch. The resulting $`h_X^0`$ has both branches as eigenvectors and extends at most one site beyond either edge. Local strength stays bounded since there are only constantly many subsets per term.

**Recombine the subtractions before cutting.** With $`H_0=\sum_X h_X^0`$ this gives

```math
H-H_0=\sum_{s,S}\big(d_{s,S} B_{s,S}
+\overline{d_{s,S}} B_{s,S}^\dagger\big).
```

There are $`O(n)`$ distinct pairs $`(s,S)`$, so the sum of norms in this representation is $`O(n^2 q)`$. This bound survives deleting any subset of its terms.

### Interpolate the two probabilities

Suppose $`0\lt q\lt n^{-10}`$ and put $`h=n^{-10}/q\gt1`$. Use the fixed decomposition just constructed for both the full and cut generators with

```math
K_j(u)=K_j^0+u\Delta K_j,\qquad
H(u)=H_0+u(H-H_0).
```

Every real $`u`$ gives Lindblad generators, and $`u=1`$ restores the full original dynamics. For $`|u|\le h`$ the local strength is uniformly bounded. Indeed the scaled Hamiltonian corrections have total norm $`O(h n^2 q)`$ and the scaled jump corrections have summed squared norms $`O(h^2 n q^2)`$. The range is fixed.

For either experiment at a fixed $`t\le an`$, let $`F(u)`$ be the full probability minus the cut probability. Equation (2) gives $`|F(u)|\le C e^{-bn}`$ throughout this interval. At zero both evolutions preserve the branches and can only change their relative phase on $`G_+`$. Both probabilities vanish there. Nonnegativity for real $`u`$ on both sides of zero gives $`F(0)=F'(0)=0`$.

For either generator $`A(u)`$ the induced trace-norm bounds are

```math
\begin{aligned}
\|A'\|_{1\to1}&\le C n^2 q,\\
\|A''\|_{1\to1}&\le C n q^2,\qquad A'''=0.
\end{aligned}
```

Indeed, the first dissipative derivative is bounded by a constant times $`\sum_j\|K_j(u)\|\|\Delta K_j\|=O(nq)`$, and the second by a constant times the sum of squared corrections. Differentiating the exponential three times gives ordered Duhamel integrals with three first derivatives or one first and one second derivative. All intervening channels are trace-norm contractions. The integration volumes give

```math
\begin{aligned}
|F'''(u)|&\le C\big[t^3(n^2q)^3+t^2(n^2q)(nq^2)\big]\\
&\le C n^9 q^3.
\end{aligned}
```

Taylor's theorem at zero, evaluated first at $`h`$, now yields

```math
\begin{aligned}
|F''(0)| &\le C(e^{-bn}/h^2+h n^9 q^3)\\
&= C q^2(n^{20}e^{-bn}+n^{-1}).
\end{aligned}
```

Evaluating the same expansion at $`1`$ gives $`|F(1)|\le |F''(0)|/2+C n^9 q^3=O(q^2)`$. This proves (1) uniformly, including infidelities smaller than any exponential in the chain length.
