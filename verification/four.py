"""Check the two-pair recipe including crossing matrix entries."""
from math import log, floor, comb

import numpy as np
from numpy.testing import assert_allclose

from check import channel, effect, inverse, rates, require, weighted_bounds


def parameters(eta):
    r, a, b, D = rates(eta)
    lo = log(b / D) / log(r)
    hi = min(1., log(D / a) / (2 * log(r)))
    delta = (lo + hi) / 2
    require(0 < lo < delta < hi, "empty split interval")
    require(max(b / r**delta, a * r**(2 * delta)) < D, "exponent")
    return delta


def trial(N, eta, rng):
    r, _, _, _ = rates(eta)
    u = floor((1 - parameters(eta)) * N)
    c = (1 + eta) / 2
    T = r**N
    U = T * (1 + 1 / (1 - r**(-2) / c))
    _, adjoint = channel(N, eta)
    X = rng.normal(size=(N + 1, N + 1)) + 1j * rng.normal(size=(N + 1, N + 1))
    A = X + X.conj().T
    A /= np.linalg.norm(A, 2)
    B = inverse(A, eta)
    m = np.arange(N + 1)
    P = np.diag((m <= u).astype(float))
    low = P @ B @ P
    R = P @ np.diag(r**m)
    high, G = np.zeros_like(B), np.zeros_like(B)
    bounds = weighted_bounds(N, eta)
    cost = r**u * (3 - 2 * eta)**N
    for j in range(u + 1, N + 1):
        v = B[:, j].copy()
        v[j] /= 2
        v[j + 1:] = 0
        t = T * c**(N - j)
        high[:, j] += v
        high[j, :] += v.conj()
        G[j, j] += t
        G += np.outer(v, v.conj()) / t
        cost += U * (t * sum(comb(i, j) * eta**j * (1 - eta)**(i-j)
                             for i in range(j, N + 1)) + bounds[j] / t)
    assert_allclose(low + high, B, atol=1e-11)
    mean, second = np.zeros_like(B), np.zeros_like(B)
    for H, W, scale in [(low, R, r**u), (high, G, U)]:
        for sign in [-1, 1]:
            click = (W + sign * H) / (2 * scale)
            effect(click)
            score = sign * 4 * scale
            mean += score * click / 4
            second += score**2 * click / 4
    assert_allclose(adjoint(mean), A, atol=1e-7, rtol=0)
    require(np.linalg.eigvalsh(adjoint(second)).max() <= 4 * cost * (1 + 1e-10),
            "second moment")
    # Dropping the low-high coherences must fail the reconstruction.
    Q = np.eye(N + 1) - P
    require(np.linalg.norm(adjoint(low + Q @ B @ Q) - A) > 1e-7, "missing coherences")


if __name__ == "__main__":
    rng = np.random.default_rng(1138)
    for eta in (.1, .25, .5, .8):
        q = 1 - eta
        r, a, b, D = rates(eta)
        p = (1 + q) / (1 + 2*q)
        threshold = log(b) / (2 * log(r))
        print(f"eta={eta:.2f}  p={p:.6f}  severe-loss threshold={threshold:.6f}")
        if eta in (.1, .5):
            require((p > threshold) == (eta == .1), "sufficient lower-bound condition")
        trial(4, eta, rng)
        trial(7 if eta > .1 else 5, eta, rng)
    for eta in np.linspace(.02, .98, 97):
        parameters(eta)
    print("PASS  8 four-setting cases, 97 split intervals, omitted coherences rejected")
