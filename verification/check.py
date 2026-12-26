"""Reproduce small-cutoff and large-cutoff checks for oscillator readout."""
import argparse
from math import comb, log, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import linprog
from scipy.special import gammaln, logsumexp
from scipy.stats import binom


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def rates(eta):
    q = 1 - eta
    r = (1 + q) / eta
    a = (1 + 3 * q) / eta
    b = r * (1 + 2 * q)
    D = (q + sqrt(1 + q)) ** 2 / eta
    require(a < D < b < r**2, "exponential ordering")
    return r, a, b, D


def channel(N, eta):
    """Construct both maps from vacuum beam-splitter amplitudes."""
    kraus = []
    for lost in range(N + 1):
        amplitudes = [
            sqrt(comb(i, lost) * eta ** (i - lost) * (1 - eta) ** lost)
            for i in range(lost, N + 1)
        ]
        kraus.append(np.diag(amplitudes, k=lost))

    def forward(X):
        return sum(K @ X @ K.T for K in kraus)

    def adjoint(X):
        return sum(K.T @ X @ K for K in kraus)

    assert_allclose(adjoint(np.eye(N + 1)), np.eye(N + 1), atol=2e-14)
    return forward, adjoint


def inverse(A, eta, sign=-1):
    """Candidate inverse adjoint, with a switch for a negative control."""
    B = np.zeros_like(A, dtype=complex)
    for i, j in np.ndindex(A.shape):
        B[i, j] = eta ** (-(i + j) / 2) * sum(
            (sign * (1 - eta)) ** ell * sqrt(comb(i, ell) * comb(j, ell))
            * A[i - ell, j - ell] for ell in range(min(i, j) + 1)
        )
    return B


def effect(E):
    assert_allclose(E, E.conj().T, atol=2e-11)
    vals = np.linalg.eigvalsh(E)
    require(vals[0] >= -2e-11 and vals[-1] <= 1 + 2e-11, "invalid binary effect")


def root_fidelity(rho, sigma):
    """Trace norm of sqrt(rho) sqrt(sigma), including both outcome blocks."""
    def psqrt(X):
        vals, vecs = np.linalg.eigh(X)
        require(vals.min() > -2e-14, "nonpositive density matrix")
        return (vecs * np.sqrt(np.maximum(0, vals))) @ vecs.conj().T

    return np.linalg.svd(psqrt(rho) @ psqrt(sigma), compute_uv=False).sum()


def hard_pair(N, eta, forward):
    """Verify the signed shift and the collapse to a single coherence."""
    q = 1 - eta
    y = q / (q + sqrt(1 + q))
    k = min(N - 1, round(N * (1 + q * y) / (1 + q)))
    weights = np.array([
        q**l * sqrt(comb(N, l) * comb(k, l)) / eta ** ((N + k) / 2)
        for l in range(k + 1)
    ])
    Z = weights.sum()
    I = np.eye(N + 1)
    t = 0.4
    states = [(1 - t) * np.outer(I[N], I[N]) for _ in range(2)]
    shift = np.zeros_like(I)
    for l, weight in enumerate(weights):
        shift[N - l, k - l] = (-1)**l
        for idx, sign in enumerate((1, -1)):
            v = (I[N - l] + sign * (-1)**l * I[k - l]) / sqrt(2)
            states[idx] += t * weight / Z * np.outer(v, v)
    for rho in states:
        assert_allclose(np.trace(rho), 1, atol=2e-14)
        require(np.linalg.eigvalsh(rho).min() > -2e-14, "invalid source")
    A = (shift + shift.T) / 2
    require(np.linalg.norm(A, 2) <= 1 + 1e-14, "shift is not a contraction")
    assert_allclose(np.trace(A @ (states[0] - states[1])), t, atol=2e-14)
    plus, minus = map(forward, states)
    delta = np.zeros_like(I)
    delta[N, k] = delta[k, N] = t / Z
    assert_allclose(plus - minus, delta, atol=2e-14, rtol=2e-12)
    h = plus[N, N] + plus[k, k]
    # Rationalized defect avoids the subtraction of two nearly equal roots.
    defect = (t / Z)**2 / (h + sqrt(h**2 - (t / Z)**2))
    assert_allclose(1 - root_fidelity(plus, minus), defect, atol=8e-14, rtol=1e-8)
    bound = t**2 / ((1 - t) * Z**2 * binom.pmf(k, N, eta))
    require(defect <= bound * (1 + 1e-12), "fidelity estimate")
    return A


def diagonal_checks(N, eta, P):
    """Test parity, a signed input pair, and an independent range LP."""
    q = 1 - eta
    r, a, _, _ = rates(eta)
    d = N + 1
    j = np.arange(d)
    parity = (-1.)**j
    assert_allclose(P @ ((-r)**j), parity, atol=2e-9)
    assert_allclose(P @ (r**(2 * j)), a**j, rtol=2e-13)
    u = binom.pmf(j, N, (1 + q) / (1 + 3 * q)) * parity
    top = np.eye(d)[N]
    s = (-1 / a)**N
    v = u - s * top
    base = (abs(u) + top) / 2
    rho, sigma = base + .2 * v, base - .2 * v
    require(min(rho.min(), sigma.min()) >= -1e-14, "negative input mass")
    assert_allclose([rho.sum(), sigma.sum()], [1, 1], atol=2e-14)
    assert_allclose((rho - sigma) @ parity, .4 * (1 - a**(-N)), atol=2e-14)
    chi = np.sum(((rho - sigma) @ P)**2 / (sigma @ P))
    require(chi <= .4**2 / .3 * a**(-N) * (1 + 1e-10), "diagonal chi-square")

    # Minimize the infinity norm of a statistic whose source bias is <= eps.
    eps = .04
    constraints = np.vstack([np.c_[P, np.zeros(d)], np.c_[-P, np.zeros(d)],
                             np.c_[np.eye(d), -np.ones(d)], np.c_[-np.eye(d), -np.ones(d)]])
    result = linprog(np.r_[np.zeros(d), 1.], A_ub=constraints,
                     b_ub=np.r_[parity + eps, -parity + eps, np.zeros(2 * d)],
                     bounds=(None, None), method="highs")
    require(result.success, result.message)
    assert_allclose(result.fun, (1 - eps) * r**N, rtol=2e-6)


def weighted_bounds(N, eta):
    """Finite envelope from Jensen, binomial peak masses and unit row norm."""
    q = 1 - eta
    _, _, _, D = rates(eta)
    y = q / (q + sqrt(1 + q))
    peak = [binom.pmf(min(i, int((i + 1) / (1 + q))), i, 1 / (1 + q))
            for i in range(N + 1)]
    bounds = []
    for m in range(N + 1):
        total = 0.
        for l in range(m + 1):
            inner = sum(comb(i, l) / comb(N, l) * (1 + q)**(i - N) * peak[i - l]
                        for i in range(l, N + 1))
            total += binom.pmf(l, N, y) * comb(m, l) / comb(N, l) * inner
        bounds.append(eta**(N - m) * D**N * total)
    return np.array(bounds)


def grouped_checks(A, B, eta, adjoint, S, bounds):
    """Build labeled click effects and test the induced first and second moments."""
    d = len(A)
    N = d - 1
    r, a, _, D = rates(eta)
    groups = int(2 * log(r) / log(D / a)) + 1
    require(a * r**(2 / groups) < D, "block span too large")
    if eta == .5:
        require(groups == 13, "half-transmission schedule")
    blocks = np.array_split(np.arange(d), min(d, groups))
    c = (1 + eta) / 2
    C = 1 + 1 / (1 - 1 / (c * r**2))
    mean = np.zeros_like(B)
    second = np.zeros_like(B)
    bound = 0.
    for block in blocks:
        u = int(block[-1])
        L = r**u
        W = np.zeros_like(B)
        H = np.zeros_like(B)
        for m in block:
            v = B[:, m].copy()
            v[m + 1:] = 0
            v[m] /= 2
            H[:, m] += v
            H[m, :] += v.conj()
            t = L * c**(u - m)
            W[m, m] += t
            W += np.outer(v, v.conj()) / t
            bound += L * (t * S[m] + bounds[m] / t)
        for sign in (1, -1):
            E = (W + sign * H) / (2 * C * L)
            effect(E)
            # Uniform block and sign choices. A nonclick scores zero.
            probability = 1 / (2 * len(blocks))
            score = sign * C * L / probability
            mean += probability * score * E
            second += probability * score**2 * E
    assert_allclose(adjoint(mean), A, atol=3e-8)
    actual = adjoint(second)
    upper = 2 * len(blocks) * C * bound
    require(np.linalg.eigvalsh(actual).max() <= upper * (1 + 1e-10), "menu moment")


def finite():
    rng = np.random.default_rng(4729)
    cases = [(N, eta) for N in [3, 6, 9] for eta in [.35, .5, .8]] + [(14, .5)]
    for N, eta in cases:
        d = N + 1
        r, _, b, _ = rates(eta)
        forward, adjoint = channel(N, eta)
        I = np.eye(d)
        P = np.array([np.diag(forward(np.diag(row))) for row in I])
        S = np.diag(forward(I))
        assert_allclose(S, binom.sf(np.arange(d), d, eta) / eta, atol=1e-13)
        require(np.all(np.diff(S) <= 1e-13), "weights increase")
        diagonal_checks(N, eta, P)

        # A positive sign in the inverse misreads vacuum population on |1>.
        vacuum = np.diag(I[0])
        bad = adjoint(inverse(vacuum, eta, sign=1))
        assert_allclose(bad[1, 1], 2 * (1 - eta), atol=1e-13)
        require(abs(bad[1, 1]) > .1, "negative control was not detected")

        X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        A = X + X.conj().T
        A /= np.linalg.norm(A, 2)
        targets = [A, np.diag((-1.)**np.arange(d)), hard_pair(N, eta, forward)]
        R = np.diag(r**np.arange(d))
        bounds = weighted_bounds(N, eta)
        for target in targets:
            B = inverse(target, eta)
            assert_allclose(adjoint(B), target, atol=2e-9)
            row = (abs(B)**2) @ S
            require(np.all(row <= bounds * (1 + 1e-11)), "row envelope")
            assert_allclose(np.trace(adjoint(B @ B)), row.sum(), rtol=5e-12)
            one = (I + B / r**N) / 2
            effect(one)
            assert_allclose(adjoint(r**N * (2 * one - I)), target, atol=3e-8)
            plus, minus = (R + B) / (2 * r**N), (R - B) / (2 * r**N)
            effect(plus)
            effect(minus)
            assert_allclose(adjoint(r**N * (plus - minus)), target, atol=3e-8)
            second = 2 * r**(2 * N) * adjoint(plus + minus)
            assert_allclose(np.linalg.eigvalsh(second).max(), 2 * b**N, rtol=1e-12)
            grouped_checks(target, B, eta, adjoint, S, bounds)
    print(f"PASS  {len(cases)} finite cases, 3 target observables each, wrong-sign control rejected")


def saddle():
    """Check the physical witness without constructing large dense matrices."""
    print("eta   N     k     sqrt(N) P_N(k) Z^2 / D^N")
    for eta in (.3, .5, .8):
        q = 1 - eta
        _, _, _, D = rates(eta)
        y = q / (q + sqrt(1 + q))
        x = (1 + q * y) / (1 + q)
        for N in (32, 128, 512, 2048, 8192):
            k = round(N * x)
            l = np.arange(k + 1)

            def log_choose(n):
                return gammaln(n + 1) - gammaln(l + 1) - gammaln(n - l + 1)

            log_z = logsumexp(l * log(q) + (log_choose(N) + log_choose(k)) / 2)
            log_z -= (N + k) * log(eta) / 2
            log_ratio = .5 * log(N) + binom.logpmf(k, N, eta) + 2 * log_z - N * log(D)
            # Independent evaluation via two normalized binomial laws.
            p = binom.pmf(l, N, y)
            gamma = binom.pmf(k - l, N - l, 1 / (1 + q))
            ratio = sqrt(N) * (p @ np.sqrt(gamma))**2
            assert_allclose(np.exp(log_ratio), ratio, rtol=2e-9)
            print(f"{eta:.2f}  {N:4}  {k:4}  {ratio:.6f}")
    print("PASS  log-sum and binomial evaluations agree")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--section", choices=["all", "finite", "saddle"], default="all")
    args = parser.parse_args()
    if args.section in ("all", "finite"):
        finite()
    if args.section in ("all", "saddle"):
        saddle()
