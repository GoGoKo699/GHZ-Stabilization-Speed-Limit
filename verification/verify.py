"""Reproduce finite-size checks of the four-site GHZ reservoir."""

from itertools import product
from math import exp, sqrt

import numpy as np
from scipy import sparse as sp
from scipy.linalg import expm


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def small(matrix, label, tol=1e-11):
    entries = matrix.data if sp.issparse(matrix) else np.asarray(matrix)
    error = np.max(np.abs(entries), initial=0.0)
    require(error <= tol, f"{label}, max entry error {error:.3g}")


# Site 1 is the most significant bit. Handle padded sites by taking the
# matrix element in the specified exterior bit, including on the output.
P0, P1 = np.diag([1, 0]), np.diag([0, 1])
Y = np.array([[0, -1j], [1j, 0]])


def embed(n, start, factors):
    """Tensor product on sites start,...,start+len(factors)-1."""
    require(len(factors) <= 4, "support exceeds four sites")
    local = np.ones((1, 1))
    for i, factor in enumerate(factors, start):
        if i < 1 or i > n:
            bit = int(i < 1)
            local = local * factor[bit, bit]
        else:
            local = np.kron(local, factor)
    left = sp.eye(2 ** max(start - 1, 0), format="csr")
    right = sp.eye(2 ** max(n - start - len(factors) + 1, 0), format="csr")
    return sp.kron(sp.kron(left, local, format="csr"), right, format="csr")


def reservoir(n, eps):
    """Construct the raw Hamiltonian and individual jump operators."""
    g, gamma = sqrt(eps / n), sqrt(eps) / n
    H = sp.csr_matrix((2**n, 2**n), dtype=complex)
    jumps = []
    costs = np.zeros(n)

    def charge(start, length, cost):
        # Each nonzero local tensor has unit norm before scaling.
        costs[max(0, start - 1):min(n, start - 1 + length)] += cost

    def rewrite(start, before, after, rate=1.0):
        factors = [np.outer(np.eye(2)[int(y)], np.eye(2)[int(x)])
                   for x, y in zip(before, after)]
        jump = embed(n, start, factors)
        if jump.nnz:
            jumps.append(sqrt(rate) * jump)
            charge(start, len(before), rate)

    for i in range(1, n + 1):
        weight = g if i in (1, n) else 1.0
        for start, factors, sign in [(i - 2, [P1, P1, Y, P0], 1),
                                     (i - 1, [P1, Y, P0, P1], -1)]:
            term = embed(n, start, factors)
            if term.nnz:
                H += sign * weight * term
                charge(start, len(factors), weight)
    for i in range(1, n, 2):
        rewrite(i - 1, "1100", "1010", gamma)
    for b in "01":
        rewrite(1, "01" + b, b * 3)
    for i in range(2, n):
        for x, b in product("01", repeat=2):
            rewrite(i - 1, x + "01" + b, "01" + b * 2)
    require(costs.max() <= 25, "per-site norm budget")
    return H, jumps


def path(n, eps):
    """Independent path prediction in even, then odd, wall order."""
    m, g = n // 2, sqrt(eps / n)
    weights = np.ones(m + 1)
    weights[[0, -1]] = g
    B = -np.diff(np.diag(weights), axis=0)
    amplitudes = np.zeros(n + 1)
    amplitudes[0::2] = g / weights
    Z = 2 + (m - 1) * g**2
    return B, amplitudes / sqrt(Z), Z


def rightmost(n):
    """Return the one-based rightmost 01 bond, or zero on unary strings."""
    words = np.arange(2**n)
    result = np.zeros_like(words)
    for i in range(1, n):
        result[((words >> (n - i - 1)) & 3) == 1] = i
    return result


def check_chain(n, eps):
    gamma = sqrt(eps) / n
    H, jumps = reservoir(n, eps)
    B, psi, Z = path(n, eps)
    dim = 2**n
    unary = [int("1" * j + "0" * (n - j), 2) for j in range(n + 1)]
    reset = [int("1" * (j - 1) + "01" + "0" * (n - j - 1), 2)
             for j in range(1, n)]
    good = unary + reset
    outside = np.ones(dim, dtype=bool)
    outside[good] = False
    V = rightmost(n)
    require(np.array_equal(np.flatnonzero(V == 0), unary), "unary subspace")

    # Compare the entire action on G, including possible leakage out of G.
    small(H - H.getH(), "Hermiticity")
    ordered = unary[::2] + unary[1::2]
    small(H[outside][:, good], "Hamiltonian leakage")
    small(H[:, reset], "motion during reset")
    reduced = -1j * H[ordered][:, ordered].toarray()
    expected = np.zeros_like(reduced)
    split = n // 2 + 1
    expected[split:, :split] = B
    expected[:split, split:] = -B.T
    small(reduced - expected, "unary hopping")
    dark = np.zeros(dim)
    dark[unary] = psi
    small(H @ dark, "dark Hamiltonian")
    small(np.linalg.norm(dark) - 1, "normalization")
    fidelity = abs(dark[0] + dark[-1])**2 / 2
    small(fidelity - 2 / Z, "GHZ fidelity")
    require(1 - fidelity <= eps / 4 + 1e-14, "infidelity bound")

    # Entries give target row, source column and squared matrix element.
    transitions = np.zeros((len(good), len(good)))
    for jump in jumps:
        restricted = jump[:, good]
        require(restricted.nnz <= 1, "distinct jumps on G")
        small(restricted[outside], "jump leakage")
        small(jump @ dark, "dark jump")
        transitions += abs(restricted[good].toarray())**2
    predicted = np.zeros_like(transitions)
    for j in range(1, n):
        if j % 2:
            predicted[n + j, j] = gamma
        predicted[0 if j == 1 else n + j - 1, n + j] = 1
    small(transitions - predicted, "reset and return rates")

    # Compute the Heisenberg drifts as matrices. Zeroing V on G gives
    # the killed observable. Diagonality makes entrywise bounds sufficient.
    rate = sum(J.getH() @ J for J in jumps)
    small(rate - sp.diags(rate.diagonal()), "diagonal total rate")
    for observable, target, label in [
        (V, n * gamma - (V > 0).astype(float), "rightmost drift"),
        (V * outside, -(1 - n * gamma) * outside, "killed drift"),
    ]:
        A = sp.diags(observable, format="csr", dtype=float)
        drift = 1j * (H @ A - A @ H) - (rate @ A + A @ rate) / 2
        for J in jumps:
            drift += J.getH() @ (A @ J)
        values = drift.diagonal().real
        small(drift - sp.diags(values), label + " off-diagonal or imaginary")
        require(np.all(values <= target + 1e-11), label)

    # A complex bright-to-dark coherence should decay at real rate gamma/4.
    U, sigmas, Vh = np.linalg.svd(B, full_matrices=False)
    sigma = sigmas[-1]
    eigenvalue = -gamma / 4 + 1j * sqrt(sigma**2 - (gamma / 4)**2)
    bright = np.zeros(dim, dtype=complex)
    bright[unary[::2]] = Vh[-1]
    bright[unary[1::2]] = -eigenvalue * U[:, -1] / sigma
    bright /= np.linalg.norm(bright)
    small(np.vdot(dark, bright), "orthogonality")
    small((-1j * H - rate / 2) @ bright - eigenvalue * bright, "bright mode")
    if n == 4:
        check_channel(H, jumps, dark, bright, outside, gamma, eigenvalue)
    return fidelity, sigma / gamma


def check_channel(H, jumps, dark, bright, outside, gamma, eigenvalue):
    """Evaluate the full four-qubit channel in column vectorization."""
    dim = len(dark)
    identity = np.eye(dim)
    rate = sum(J.getH() @ J for J in jumps)
    K = (-1j * H - rate / 2).toarray()
    L = np.kron(identity, K) + np.kron(K.conj(), identity)
    for J in jumps:
        dense = J.toarray()
        L += np.kron(dense.conj(), dense)

    def vec(matrix):
        return matrix.ravel(order="F")

    def projector(state):
        return np.outer(state, state.conj())

    P = projector(dark)
    small(vec(identity) @ L, "trace preservation")
    small(L @ vec(P), "stationarity")
    gain = (L.conj().T @ vec(P)).reshape((dim, dim), order="F")
    small(gain - gain.conj().T, "Hermitian dark gain")
    require(np.linalg.eigvalsh(gain)[0] >= -1e-11, "monotone dark population")
    mode = vec(np.outer(bright, dark))
    small(L @ mode - eigenvalue * mode, "Lindbladian coherence eigenmode")
    evolved = expm((32 / gamma) * L)
    small(vec(identity) @ evolved - vec(identity), "channel trace", 1e-9)

    def adjoint(effect):
        result = (evolved.conj().T @ vec(effect)).reshape((dim, dim), order="F")
        small(result - result.conj().T, "Hermitian effect", 1e-9)
        return (result + result.conj().T) / 2

    # Maximize over arbitrary density operators by taking the largest
    # eigenvalue of the Heisenberg effect on the allowed input space.
    bad = np.diag(outside.astype(float))
    good = identity - bad
    loss = good @ adjoint(identity - P) @ good
    residual = np.linalg.eigvalsh(adjoint(bad))[-1]
    contraction = np.linalg.eigvalsh(loss)[-1]
    require(residual <= 0.018 + 1e-9, "remaining mass outside G")
    require(np.linalg.eigvalsh(loss - 0.53 * (good - P))[-1] <= 1e-9,
            "infidelity contraction on G")

    # Superpositions mix dark, oscillating and initially illegal sectors.
    illegal = identity[np.flatnonzero(outside)[0]]
    state = (dark + 1j * bright + illegal) / sqrt(3)
    output = (evolved @ vec(projector(state))).reshape((dim, dim), order="F")
    small(output - output.conj().T, "Hermitian output", 1e-9)
    require(np.linalg.eigvalsh(output)[0] >= -1e-9, "positive output")
    require(np.vdot(dark, output @ dark).real >= 1 / 3 - 1e-9, "dark population")
    residual_text = "<1e-9" if abs(residual) < 1e-9 else f"{residual:.3e}"
    print(f"n=4 channel    residual {residual_text}    loss on G={contraction:.3e}")


def check_estimates():
    ratios = []
    for n, eps in product((4, 6, 8, 16, 32, 80, 160), (1 / 8, 0.05, 1e-6)):
        B, psi, Z = path(n, eps)
        g, gamma = sqrt(eps / n), sqrt(eps) / n
        sigma = np.linalg.svd(B, compute_uv=False)[-1]
        bound = 1 / sqrt((n / 2)**2 + (n / 2) / g**2)
        small(B @ psi[::2], "path null vector")
        require(sigma >= bound - 1e-13 and bound >= gamma, "singular value bound")
        ratios.append(sigma / gamma)
        T = 32 / gamma
        missed = 9 * exp(-8) + 2 * n / T
        require(1 - (1 - missed) / Z <= 0.53, "return probability bound")
        require(n / ((1 - n * gamma) * T) <= 0.018, "cleanup bound")
    print(f"{len(ratios)} path checks    min sigma/gamma={min(ratios):.6f}")


if __name__ == "__main__":
    count = 0
    for size in range(4, 17, 2):
        fidelity, ratio = check_chain(size, 1 / 8)
        print(f"n={size:2d}    GHZ fidelity={fidelity:.9f}    sigma/gamma={ratio:.6f}")
        count += 2**size
    check_estimates()
    print(f"PASS    {count:,} basis strings covered by full-space checks")
