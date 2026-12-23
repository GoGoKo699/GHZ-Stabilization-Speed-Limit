# Stabilizing a prescribed positive wall profile

The [alternating reservoir](reservoir.md) detects an error whenever a wall occupies an odd position. That detector would disturb the state prescribed here. Every wall position has a positive amplitude. Instead, two local jumps compare neighboring amplitudes and send the detected differences to the same return string.

## Exact target and optimal time

For even $`n=2m\ge2`$ and $`0\lt\varepsilon\le1/8`$, let $`|j\rangle=|1^j0^{n-j}\rangle`$ and let $`\mathcal U`$ be their span. Define

```math
\begin{aligned}
u&=(1,a,\ldots,a,1),\quad a\gt0,\\
a^2&=\frac{2\varepsilon}{(n-1)(1-\varepsilon)},\\
|d\rangle&=Z^{-1/2}\sum_{j=0}^n u_j|j\rangle,\quad
Z=\frac{2}{1-\varepsilon}.
\end{aligned}
```

**Theorem.** A time-independent generator on the chain alone, with terms on at most four consecutive sites and [local strength](model.md#what-counts-as-local) at most one, has $`\sigma=|d\rangle\langle d|`$ as its unique stationary state and satisfies

```math
t_{\rm mix}(1/4)\le 5040\,n/\sqrt{\varepsilon}.
```

Indeed $`Z=2+(n-1)a^2`$, so the stationary overlap probability with the plus GHZ state is exactly $`1-\varepsilon`$. The [general speed limit](speed-limit.md) therefore gives a matching order for all sufficiently large even lengths. The tolerance $`1/4`$ measures distance to $`\sigma`$ itself.

The [positive ground path](https://github.com/GoGoKo699/GHZ-Ground-State-Gap/blob/889d03c2cd1b693f83fe09038b719a01c2144446/science/ground-path.md) fixes these amplitudes. Here we change the Hamiltonian while retaining its zero-energy eigenvector. The [signed path estimate](https://github.com/GoGoKo699/GHZ-Ground-State-Gap/blob/79291654c1efd84b4df68f71728680da3f53ac6b/science/signed-path.md) controls motion until the first jump. The [interval obstruction](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/a1c3bd19a85dcf0df26ba5bebede6d256f358795/science/interval-jumps.md) explains why retaining the positive Hamiltonian is costly. This page gives the local implementation and the proof that the full channel mixes.

## Two differences feed one return

Pair sites $`2r-1,2r`$ into cell $`r`$. Let $`\ell_1=h_m=a`$, with all other entries of $`\ell,h`$ one. In working time $`s`$ set $`\gamma=\sqrt{\varepsilon}/n`$. Write $`P_b=|b\rangle\langle b|`$ for a cell projector. Define

```math
\begin{aligned}
D_{2r-1}&=(P_{11})_{r-1}\otimes
[|01\rangle(\ell_r\langle00|-\langle10|)]_r,\\
D_{2r}&=[|01\rangle(\langle10|-h_r\langle11|)]_r
\otimes(P_{00})_{r+1}.
\end{aligned}
```

Omit nonexistent neighbor projectors and extend by identities. Use $`H_0=\sum_j(-1)^{j-1}D_j^\dagger D_j`$ and separate jumps $`\sqrt\gamma\,D_j`$. Separating them makes the rates add even though their outputs coincide on the path.

Call a substring $`01`$ on sites $`k,k+1`$ a mark at bond $`k`$. Add the following cleanup jumps whenever the window fits. Each rewrite $`b\to c`$ at rate $`q`$ means one jump $`\sqrt q\,|c\rangle\langle b|`$ on the indicated window. Use a separate jump for each of the four choices of $`xy`$.

| Bond | Sites | Rewrite | Rate |
| --- | --- | --- | --- |
| $`k=1`$ | 1, 2 | $`01\to00`$ | 2 |
| Odd $`k\ge3`$ | $`k-2,\ldots,k+1`$ | $`xy01\to0100`$ | 2 |
| Odd $`k`$ | $`k,\ldots,k+2`$ | $`011\to111`$ | 4 |
| Even $`k`$ | $`k,k+1`$ | $`01\to11`$ | 2 |

Each site sees at most four probes, each costing at most $`2(1+\gamma)`$ for the Hamiltonian norm and squared jump norm together. The first two cleanup rows jointly cost at most 16 per site, since at most two of their windows overlap a site. The last two rows cost at most 8 and 2. As $`\gamma\le1/(2\sqrt8)`$, the sum is below 36. For the physical generator divide $`H_0`$ by 36 and all jumps by six. Thus $`T_{36s}=e^{s\mathcal L_0}`$ for working generator $`\mathcal L_0`$. All couplings stay on without feedback or postselection.

For odd $`k`$ the return string is

```math
|R_k\rangle=|1^{k-1}01\,0^{n-k-1}\rangle .
```

The marked cell is outside every probe's local input support there. Its neighbors fail the required projector tests for the probes that could act, and all other cells are uniform with the wrong input or neighbor. Hence every probe annihilates this string. Its only transition is to $`R_{k-2}`$ or, at $`k=1`$, to the all-zero endpoint, at rate two. For example,

```math
111101\to110100\to010000\to000000 .
```

## Motion before a jump

On wall amplitudes $`x`$ write

```math
\begin{aligned}
z&=(ax_0,x_1,\ldots,x_{n-1},ax_n),\\
(Bx)_j&=z_{j-1}-z_j,\qquad
S=\mathrm{diag}(1,-1,\ldots,1,-1).
\end{aligned}
```

Each of the two probes in cell $`r`$ sends the path input to $`R_{2r-1}`$ with amplitude $`(Bx)_j`$ for its row $`j`$. Their effects preserve the path, since the two possible source strings with the same exterior are both wall strings. Cleanup vanishes there. Hence $`Bd=0`$ proves stationarity. On $`\mathcal U`$ set

```math
H_p=B^\dagger S B,\quad K=B^\dagger B,\quad
A=-iH_p-\gamma K/2,\quad Q=I-\sigma .
```

Here is the key estimate from the [signed path proof](https://github.com/GoGoKo699/GHZ-Ground-State-Gap/blob/79291654c1efd84b4df68f71728680da3f53ac6b/science/signed-path.md), including its mechanism. Let $`R`$ swap each consecutive pair of rows of $`B`$. The map $`J`$ fixes even coordinates and sends odd $`x_j`$ to $`z_{j-1}+z_{j+1}-x_j`$. Then $`BJ=RB`$ and $`\|(J-I)x\|\le\sqrt2\|Bx\|`$. Put $`U=(B^+)^\dagger`$ using the Moore–Penrose inverse. For $`x\perp d`$, each coordinate of $`Ux`$ is a partial sum of $`x_j u_j/a`$ from the left, by $`B^\dagger U=Q`$. Subtract half the zero total from each partial sum. Cauchy–Schwarz gives $`\|U\|\le\sqrt{nZ}/(2a)\le1/(2\gamma)`$.

Since $`RS=-SR`$, the matrix $`L=i\gamma U^\dagger RSU`$ is Hermitian. The antisymmetric part of $`Ux`$ under each pair swap has total squared norm $`\sum_{j\ {\rm odd}}|(Qx)_j|^2/2`$, by taking pair differences. The map $`RS`$ exchanges the symmetric and antisymmetric parts. Consequently $`\|L\|\le\sqrt2\gamma\|U\|\le1/\sqrt2`$. Also $`BU^\dagger=I`$ gives $`\|BL\|\le1/2`$, and $`LH_p=i\gamma QJ`$.

For $`x'=Ax`$ in $`d^\perp`$ use $`E=x^\dagger(I-L/3)x`$, between $`3/4`$ and $`5/4`$ times the squared norm. At unit norm, with $`b=\|Bx\|`$, differentiation gives

```math
\begin{aligned}
-E'/\gamma&=b^2+\tfrac23\mathrm{Re}\langle x,Jx\rangle
-\tfrac13\mathrm{Re}\langle Bx,BLx\rangle\\
&\ge b^2+\tfrac23-(2\sqrt2/3+1/6)b\ge0.35 .
\end{aligned}
```

By homogeneity $`E'\le-0.28\gamma E`$. This controls the entire transient,

```math
\|e^{sA}Q\|^2\le\tfrac53 e^{-0.28\gamma s},
\qquad \|e^{8A/\gamma}Q\|^2\lt0.18 .
```

This bounds survival before a jump. It remains to count how much of the population that jumped has reached the endpoint.

## Entering the path and return space

Let $`P`$ project onto $`\mathcal G`$, the span of $`\mathcal U`$ and all odd return strings. Write $`F=I-P`$. Every jump $`C`$ obeys $`FCP=0`$. The Hamiltonian and each effect $`C^\dagger C`$ commute with $`P`$ by the path and return rules. Thus the outside population $`f=\mathrm{tr}(F\rho)`$ cannot increase. In fact its derivative is the negative of the total jump flux from the outside block into $`P`$.

Let $`V`$ be diagonal with value the rightmost mark index, zero for an unmarked string. Put $`W=FVF`$. Each probe effect couples strings differing only at a site flanked by $`1,0`$, with virtual boundary bits one at the left and zero at the right. Thus both inputs have identical marks. Every effect and the Hamiltonian commute with $`V`$.

On marked strings the cleanup drift of $`V`$ is at most $`-2`$. A rightmost even mark moves left or disappears. A rightmost odd mark can advance by one only when the following bit is one. Then the rate-four rule $`011\to111`$ decreases the index by at least one, outweighing the rate-two advance. For example, $`011111\to001111`$ shows why this additional rule matters. Earlier marks cannot overtake the rightmost mark. The cleanup contribution is diagonal because each rewrite has just one input pattern.

For fixed exterior bits, each probe has two inputs with common $`V_{\rm in}`$ and a single output with $`V_{\rm out}`$. Its drift on that block equals

```math
\gamma(V_{\rm out}-V_{\rm in})D_j^\dagger D_j .
```

Only a newly created odd mark can increase the index. The suffix following the rightmost mark consists of ones followed by zeros, so a probe increasing the index must act at the last one or the first zero of that suffix. This gives at most two eligible probes per string. On each block the effect is bounded by twice the diagonal projector on its two inputs. Summing these bounds gives at most $`4n\gamma I`$ for the positive drift, including on coherent inputs.

Compress this inequality to $`F`$, using $`W\le V`$ in the jump gains. All other blocks of $`\mathcal L_0^*(W)`$ vanish by invariance. Consequently, for $`\tau=10/\gamma`$,

```math
\begin{aligned}
\mathcal L_0^*(W)&\le-(2-4n\gamma)F,\\
f(\tau)&\le\frac{nf(0)}{(2-4n\gamma)\tau}\le0.1 f(0).
\end{aligned}
```

The second line integrates the first using $`0\le W\le nF`$ and monotonicity of $`f`$.

## Completing returns and mixing

For an input supported on $`\mathcal G`$ write $`X`$ for the path block, $`r_k`$ for population on $`R_k`$ and $`b_j`$ for row $`j`$ of $`B`$. With $`r_{n+1}=0`$, the equations for odd $`k`$ are

```math
\begin{aligned}
\dot X&=AX+XA^\dagger+2r_1|0\rangle\langle0|,\\
\dot r_k&=2r_{k+2}-2r_k+
\gamma\sum_{j=k}^{k+1} b_jXb_j^\dagger .
\end{aligned}
```

Each jump acts on the path or a single return string in this span. Coherences between these sectors do not enter the equations. Only a completed return increases $`p=\langle d|\rho|d\rangle`$, with $`\dot p=2r_1/Z`$.

To count first returns drop the reinjection term from the path equation. Its solution is then $`e^{sA}X(0)e^{sA^\dagger}`$. Its lost trace feeds the return strings, since $`A+A^\dagger=-\gamma K`$. Restoring the term can only increase the path block in positive order by variation of constants and then increase each return population by positivity of the one-way transition kernels.

By $`8/\gamma`$ at least 0.82 of the initial orthogonal path weight has jumped. Each return needs at most $`n/2`$ steps of rate two, of total mean at most $`n/4`$. Markov's inequality leaves at most $`n\gamma/8`$ still waiting after another $`2/\gamma`$. The same estimate covers initial return weight. Thus

```math
p(\tau)-p(0)\ge
\frac{0.82(1-n\gamma/8)}{Z}(1-p(0))
\ge\frac{1-p(0)}{3}.
```

For any initial state, after $`k`$ blocks the trace distance to its normalized projection into $`P`$ is at most $`0.1^{k/2}`$. Projecting and normalizing a purification gives this bound since the squared overlap is $`1-f(k\tau)`$. Evolve both states for another $`k`$ blocks. Contractivity and the square-root bound on distance to a pure state yield

```math
D(T_{72k\tau}(\rho),\sigma)
\le 0.1^{k/2}+(2/3)^{k/2}.
```

This tends to zero, proving global attraction and uniqueness. At $`k=7`$ it is below $`1/4`$, giving the physical time in the theorem.

## What the signs change

For the same target, [dark adjacent-pair jumps with the positive path Hamiltonian](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/f986230ee1bf046e4085e5c0ddca48406f694749/science/boundary-mixing.md) have optimal time of order $`n^3/\varepsilon`$. Even allowing [dark jumps on intervals of fixed length](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/a1c3bd19a85dcf0df26ba5bebede6d256f358795/science/interval-jumps.md) leaves a lower bound of order $`n^2/\varepsilon`$ if the Hamiltonian preserves the path and restricts to a real multiple of $`K`$ up to a scalar shift. A dark jump annihilates the desired ket. The signed design removes that Hamiltonian restriction. The general two-site optimum remains open.

## Six qubits

Take $`n=6`$, $`\varepsilon=1/11`$, $`a=1/5`$ and $`\gamma=1/(6\sqrt{11})`$. The [numerical checks](../verification/check_wall.py) give the squared norm at $`8/\gamma`$ as **0.000233268789130557** on the orthogonal path space. Including the stationary direction gives one. For the positive Hamiltonian with the same damping the corresponding orthogonal value is $`e^{-8\lambda_{\min}(BB^\dagger)}\approx0.900937069261`$.

At the same working time $`s=8/\gamma`$, about 5731.13 physical units, the largest eigenvalue of $`T_{36s}^*(I-\sigma)`$ maximizes infidelity over all inputs. Compressing the effect first restricts the input support. These floating-point checks include coherences.

| Allowed input support | Maximum infidelity | Trace-distance upper bound |
| --- | --- | --- |
| All 64 dimensions | 0.02515934 | 0.15862 |
| Orthogonal to the path | 0.02146805 | 0.14652 |
| Orthogonal to the path and returns | 0.02146805 | 0.14652 |

These trace-distance bounds are square roots of worst-case infidelities rounded up. Direct forward evolution also gives distances for individual inputs. Write $`e_b`$ for the basis ket at bit string $`b`$. Superpositions in the table are normalized.

| Input | Infidelity | Trace distance |
| --- | --- | --- |
| $`e_{010101}`$ | 0.01320932 | 0.01615994 |
| $`e_{011111}`$ | 0.01276458 | 0.01433197 |
| $`e_{010101}+i\,e_{101011}`$ | 0.01297905 | 0.01325757 |
| $`e_{000000}+i\,e_{010101}`$ | 0.01297583 | 0.01594084 |
| $`e_{000000}-e_{111111}`$ | 0.02361925 | 0.02386419 |

The third input lies entirely outside the wall path. The fourth tests coherence between the path and its complement. The last input is the opposite GHZ phase.
