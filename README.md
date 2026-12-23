# How fast can a chain stabilize a GHZ state?

Prepare a long chain of qubits in the state with the **wrong sign** between all zeros and all ones. A local reservoir must erase that sign from any input, yet leave the desired sign almost undisturbed. How much time does that selectivity cost?

For stationary GHZ infidelity at most $`\varepsilon`$, the optimal worst-input time to come within trace distance $`1/4`$ of stationarity is

```math
\boxed{\displaystyle
\Theta\!\left(\frac{n}{\sqrt{\varepsilon}}\right).}
```

This holds on sufficiently long even open chains of $`n`$ qubits, for $`0\lt\varepsilon\le1/8`$, at fixed interaction range of at least four sites and unit per-site strength. The dynamics are time-independent and Markovian. All qubits belong to the target. **At fixed length, tightening the allowed infidelity by a factor of 100 multiplies the characteristic time scale by ten.**

## Even the stationary amplitudes can be prescribed

The [positive wall construction](science/positive-wall.md) attains the same speed when the stationary amplitudes on $`|1^j0^{n-j}\rangle`$ are fixed to $`(1,a,\ldots,a,1)`$ up to normalization, with $`a\gt0`$ and $`a^2=2\varepsilon/[(n-1)(1-\varepsilon)]`$. Every wall position now has nonzero weight. Two local comparisons of neighboring amplitudes feed a common return to the all-zero endpoint.

- [GHZ Ground-State Gap](https://github.com/GoGoKo699/GHZ-Ground-State-Gap/blob/79291654c1efd84b4df68f71728680da3f53ac6b/science/signed-path.md) proves why alternating signs on the path Hamiltonian make errors visible to those comparisons.
- [Local GHZ Stabilization](https://github.com/GoGoKo699/Local-GHZ-Stabilization/blob/a1c3bd19a85dcf0df26ba5bebede6d256f358795/science/interval-jumps.md) proves that widening dark jumps alone while keeping the positive path Hamiltonian still costs at least order $`n^2/\varepsilon`$ at fixed range.
- [The full-chain proof here](science/positive-wall.md#entering-the-path-and-return-space) controls recycling and arbitrary inputs, including coherent superpositions outside the path.

## Why both factors appear

**The speed limit.** For a time proportional to the length of the chain, the two ends evolve almost independently on each uniform input. If the plus phase is nearly stationary, neither end can forget which uniform string it started in. This protects the minus phase too. Its distance from its initial state can grow by only $`O(\sqrt{\varepsilon})`$ during that interval. The [proof](science/speed-limit.md) applies to mixed stationary states and every fixed interaction range.

**A reservoir attaining that scale.** Coherent motion transfers amplitude between neighboring positions of a domain wall. At every odd position the incoming amplitudes of the desired state cancel. Local dissipation turns population found there into a moving pair of bits that resets the chain to all zeros, where nearly half its weight enters the desired state. The [four-site construction](science/reservoir.md) needs no auxiliary qubits, feedback or postselection.

| Reading goal | Start here |
| --- | --- |
| Check the accuracy convention, local budget and optimum | [Model and theorem](science/model.md) |
| Follow the argument from the two ends to the full chain | [Scientific guide](science/README.md) |
| See why coherent inputs also converge | [Mixing proof](science/convergence.md) |
| Compare earlier constructions and speed limits | [Related work](references/README.md) |
| Learn the prerequisites | [Study guide](learning/README.md) · [Source bridge](learning/BRIDGE.md) · [30 milestones](learning/MILESTONES.md) |

The [earlier adjacent-pair construction](https://github.com/GoGoKo699/Local-GHZ-Stabilization) supplies the alternating domain-wall state. Whether adjacent two-qubit terms alone can attain the speed limit remains open.

## Reproduce the finite checks

Run from the repository root with Python 3, NumPy and SciPy.

```sh
python3 verification/verify.py
python3 verification/check_wall.py
```

The [verification guide](verification/README.md) explains the full four-qubit channel, the checks on 87,376 basis strings and the path calculations through 160 qubits. The second script checks the prescribed wall design, including a six-qubit optimization over all input states.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
