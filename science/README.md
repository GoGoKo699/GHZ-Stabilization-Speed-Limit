# From a protected sign to an optimal reservoir

A local phase flip changes the plus GHZ state into the minus GHZ state in constant time. That observation makes a useful puzzle. Why does a reservoir require a time that grows with the chain length? A phase flip also turns plus into minus. An autonomous stabilizer has to select the same phase from **both** inputs and keep it there.

## Read the argument in order

1. [Model and theorem](model.md). The stationary infidelity fixes how accurately the reservoir must hold the plus state. The mixing tolerance separately fixes how close an arbitrary evolving state must come to that stationary state.
2. [Why the opposite phase survives](speed-limit.md). Read Sections 1 and 2 for the probability and phase argument. Section 3 gives the propagation estimate. Section 4 explains why the conclusion remains uniform when the target error is exponentially small or smaller.
3. [Reservoir design](reservoir.md). Four qubits already show the key transition. The sequence $`1110\to1101\to1010\to0100\to0000`$ converts an odd wall into a left-moving mark. Local controls freeze unwanted Hamiltonian motion during the return.
4. [Convergence](convergence.md). A drift inequality brings arbitrary inputs near the path and return states. A singular-value estimate controls the time before a jump. Reinjection at the endpoint then gives a constant probability of reaching the stationary component in each time block.
5. [Prescribed positive amplitudes](positive-wall.md). When the target has weight on odd walls too, comparing amplitudes replaces detection of an occupied position. The signed path estimate controls the waiting time. The four-site rules then return a mark two sites at a time. This second construction uses a different physical clock and a separate drift proof.

## Where the gain comes from

In the alternating reservoir, if a jump lands at an interior even wall, the squared overlap with the dark state is $`g^2/Z`$. If the same population reaches the all-zero endpoint, it is $`1/Z`$. The ratio is $`1/g^2=n/\varepsilon`$. Taking the population to that endpoint costs at most $`n`$ unit-rate steps on average. This fits within the time already needed for a bright component to trigger a jump.

The overlap comparison explains the design choice. The exact mixing guarantee also needs the full-space drift and coherence bounds. This comparison alone gives no lower bound on the time of an adjacent-pair implementation.

## What the scaling means

At fixed allowed infidelity the optimal time grows linearly with length. For a sequence with $`\varepsilon=n^{-2}`$ it grows quadratically. For the alternating reservoir specifically, shrinking the trace tolerance costs an additional logarithmic factor. The universal lower bound is stated at fixed tolerance.

[Related work](../references/README.md) · [Numerical checks](../verification/README.md) · [Study route](../learning/README.md)
