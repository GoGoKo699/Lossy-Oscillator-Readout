"""Three binary settings at half transmission, including all score outcomes."""
from math import exp, log, sqrt

import numpy as np
from numpy.testing import assert_allclose

from check import channel, effect, hard_pair, inverse, require, weighted_bounds


D = 2 * (0.5 + sqrt(1.5))**2
C = 1 / (1 - exp(-0.35 / 2))
KL = 0.95 * log(1.90) + 0.05 * log(0.10)
LOW = 3**1.62
MIDDLE = 3 * exp(-0.35 * 0.81) * (1 + 3 * exp(0.35)) / 2
HIGH = 9 * exp(-KL)


def exponents():
    require(max(LOW, MIDDLE, HIGH) < D < 6, "exponential separation")
    require(0.95 * log(3) + 0.35 * 0.14 < log(3), "normalization exponent")
    # Moving the mean-index split to 0.82 breaks the low-block estimate.
    require(3**(2 * 0.82) > D, "perturbed exponent was not detected")
    print(f"low {LOW:.9f}, middle {MIDDLE:.9f}, high {HIGH:.9f}, collective {D:.9f}")


def trial(A, adjoint, row_bounds):
    N = len(A) - 1
    I = np.eye(N + 1)
    i = np.arange(N + 1)
    # Use integer comparisons so exact boundary entries stay in the intended block.
    high = 100 * i > 95 * N
    E = np.diag(high.astype(float))
    corner = (~high[:, None]) & (~high[None, :])
    low = 100 * (i[:, None] + i[None, :]) <= 162 * N
    B = inverse(A, 0.5)
    W = (I - E / 2) @ B @ E
    H = W + W.conj().T
    L = np.where(corner & low, B, 0)
    M = np.where(corner & ~low, B, 0)
    assert_allclose(L + M + H, B, atol=1e-13)
    T = 3.**N
    F = W @ W.conj().T / T + T * E
    weights = (~high) * 3.**i * np.exp(0.35 * (i - 0.81 * N))
    G = F + C * np.diag(weights)
    U = (2 + C) * T
    V = 3**(0.81 * N) / (1 - 3**(-0.5))
    require(np.linalg.norm(G, 2) <= U * (1 + 1e-12), "normalization bound")
    require(np.linalg.norm(L, 2) <= V * (1 + 1e-12), "low block bound")
    for sign in (1, -1):
        # Inspect the two positive majorants separately before combining them.
        require(np.linalg.eigvalsh((F + sign * H) / T).min() >= -2e-12,
                "high block square")
        v = np.sqrt(np.where(high, 1., C * weights))
        require(np.linalg.norm(M / v[:, None] / v[None, :], np.inf) <= 1 + 1e-12,
                "weighted middle row sum")

    plus = (G + H + M) / (2 * U)
    minus = (G - H - M) / (2 * U)
    third = (I + L / V) / 2
    outcomes = [(plus, 3 * U), (minus, -3 * U), (third, 3 * V), (I - third, -3 * V)]
    for P, _ in outcomes:
        effect(P)
    # The first two settings contribute zero on a nonclick.
    mean = sum((score / 3) * P for P, score in outcomes)
    second = sum((score**2 / 3) * P for P, score in outcomes)
    assert_allclose(adjoint(H + M + L), A, rtol=0, atol=3e-8)
    # Explicitly subtracting effects loses absolute precision at large scores.
    residual = np.linalg.norm(adjoint(mean) - A, 2)
    require(residual < 2e-6, "three-setting mean")
    assert_allclose(second / U**2, (3 * U * G + 3 * V**2 * I) / U**2, atol=2e-14)
    upper = 3 * (2 + C) * (row_bounds[high].sum() + HIGH**N + C * MIDDLE**N) + 3 * V**2
    require(np.linalg.eigvalsh(adjoint(second)).max() <= upper * (1 + 1e-11),
            "combined second moment")
    # If the third nonclick were scored as zero, the vacuum would be strongly biased.
    wrong = adjoint(mean + V * (I - third))
    require(abs(wrong[0, 0] - A[0, 0]) > 1, "missing nonclick was not detected")
    return residual


def main():
    exponents()
    rng = np.random.default_rng(9017)
    worst = 0.
    for N in (3, 10, 20, 21):
        forward, adjoint = channel(N, 0.5)
        row_bounds = weighted_bounds(N, 0.5)
        X = rng.normal(size=(N + 1, N + 1)) + 1j * rng.normal(size=(N + 1, N + 1))
        A = X + X.conj().T
        targets = (A / np.linalg.norm(A, 2), np.diag((-1.)**np.arange(N + 1)),
                   hard_pair(N, 0.5, forward))
        for target in targets:
            worst = max(worst, trial(target, adjoint, row_bounds))
    print(f"PASS  12 three-setting cases, largest mean residual {worst:.3g}")
    print("PASS  shifted split and missing nonclick rejected")


if __name__ == "__main__":
    main()
