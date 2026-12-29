"""Nonnegative refits. Exact subset recursion, no optimization library."""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod, lcm, gcd
import csv, random


def poly(S, x):
    return prod(x - i for i in S)


def deriv(S, x):
    return poly(set(S) - {x}, x)


def solve(rule, adjust, weights):
    # An affine correction integrating p_rule times 1,...,X^(ell-1).
    delta = {
        x: -sum(w * poly(rule, y) * poly(adjust - {x}, y) for y, w in weights.items())
        / (poly(rule, x) * deriv(adjust, x))
        for x in adjust
    }
    for x, d in delta.items():
        weights[x] += d


def make(n):
    ell = (n - 1) // 3
    if not ell:
        return list(range(1, n + 1))
    N = 3 * ell + 1
    core = set(range(1, N + 1))
    U = set(range(2, 2 * ell + 1, 2))
    V = U | {2 * ell + 2}
    K = core - V
    adjust = set(sorted(K)[:ell])
    rng = random.Random(n)
    intervals = [
        sorted(i for i in K if sum(t < i for t in U) == j) for j in range(ell + 1)
    ]
    for attempt in range(20):
        a = {i: F(1, abs(deriv(core, i))) if i in V else F(0) for i in range(1, n + 1)}
        solve(U, adjust, a)
        for W in product(*intervals):
            mult = rng.randint(10**9, 10**10)
            for i in W:
                a[i] += F(mult, poly(U, i) * deriv(W, i))
        for i in range(N + 1, n + 1):
            a[i] = F(i, 10**50)
        solve(K, U, a)
        solve(U, adjust, a)
        if min(a.values()) <= 0:
            continue
        if (
            min(
                sum(w * poly(K - {x}, y) for y, w in a.items()) / deriv(K, x) for x in K
            )
            <= 0
        ):
            continue
        if any(
            not sum(w * poly(S, y) for y, w in a.items())
            for S in combinations(a, ell)
            if set(S) != U
        ):
            continue
        scale = lcm(*(w.denominator for w in a.values()))
        w = [int(scale * ax) for ax in a.values()]
        divisor = gcd(*w)
        return [x // divisor for x in w]
    raise AssertionError


def run(n):
    a = make(n)
    R = range(1, n + 1)
    full = (1 << n) - 1
    best = [0] * n
    values = [0] * full
    for mask in range(1, full):
        S = {x for x in R if mask >> (x - 1) & 1}
        k = len(S)
        if all(
            sum(w * poly(S - {x}, y) for y, w in zip(R, a)) * deriv(S, x) >= 0
            for x in S
        ):
            v = [w * poly(S, y) for y, w in zip(R, a)]
            e = k + next(j for j in range(n - k) if sum(b * y**j for b, y in zip(v, R)))
        else:
            # No rule matching k moments, so there is an optimal rule
            # on fewer than k points by linear dependence.
            e = max(values[mask ^ (1 << (x - 1))] for x in S)
        values[mask] = e
        best[k] = max(best[k], e)
    dp = [0] * (full + 1)
    seq = [0] * (full + 1)
    for mask in range(1, full + 1):
        c, x = min((dp[mask ^ (1 << (x - 1))], x) for x in R if mask >> (x - 1) & 1)
        dp[mask] = c if mask == full else max(c, best[mask.bit_count()] - values[mask])
        seq[mask] = x
    assert dp[-1] == (n - 1) // 3
    order = []
    mask = full
    while mask:
        x = seq[mask]
        order.append(x)
        mask ^= 1 << (x - 1)
    return (
        n,
        full - 1,
        dp[-1],
        " ".join(map(str, a)),
        " ".join(map(str, best[1:])),
        " ".join(map(str, order[::-1])),
    )


if __name__ == "__main__":
    with open("positivefit.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow("n subsets sharp_loss masses best_exponents optimal_order".split())
        for n in range(2, 14):
            r = run(n)
            out.writerow(r)
            print(r[:3])
