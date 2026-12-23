# Studying the speed limit

Start with a puzzle about just one qubit. The operation $`Z_1`$ turns the minus cat into the plus cat immediately. Applied to the plus cat, it undoes its own work. How could a reservoir know which one to change if every small group of qubits looks identical in the two states?

The [30 milestones](MILESTONES.md) follow this question from local measurements to a speed limit and a reservoir that attains it. The [bridge](BRIDGE.md) uses Ángel Rivas and Susana F. Huelga, [*Open Quantum Systems: An Introduction*](https://arxiv.org/abs/1104.5242v2), as the common starting point for the three wall-state studies. The supplementary review by Kliesch, Gogolin and Eisert supplies the propagation background.

## A first pass

- **M01–M10.** Set up the two errors and the local clock. Read the [model](../science/model.md) beside Rivas and Huelga §§2.1–2.3, 4.2–4.3 and 5.2. Use Theorem 4.4 to compare evolving states and Theorem 5.1, Eq. (46), to check jump rates.
- **M11–M17.** Follow the argument for a fixed small infidelity first. At large enough length the ordinary propagation estimate suffices. Then return to M12–M14 for the uniform argument that covers arbitrarily small infidelities.
- **M18–M22.** Write down the four-qubit [return sequence](../science/reservoir.md#the-return-to-the-endpoint). Track the mark as it moves, and find the overlap with the dark state at the end.
- **M23–M27.** Read the [mixing proof](../science/convergence.md) alongside the [finite checks](../verification/README.md). Separate the time to reach the invariant space from the time to converge inside it.
- **M28–M30.** Rebuild the reservoir for the [prescribed positive wall](../science/positive-wall.md). Compare a small probability of avoiding a jump with the actual worst-input error after recycling.

## An accuracy check

Suppose the chain length doubles while the allowed stationary infidelity falls by a factor of four. The propagation interval doubles, and the phase error allowed per interval halves. The optimum time scale therefore grows by a factor of four at fixed mixing tolerance. This scaling comparison leaves the numerical prefactor undetermined.

[Scientific guide](../science/README.md) · [Main result](../README.md)
