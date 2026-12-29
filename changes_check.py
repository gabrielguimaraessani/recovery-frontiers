"""Exact checks of repeated changes in the optimal prefix family.

Run from a writable directory with Python 3.10+ and assertions enabled.
All moment tests are on the actual integer coefficient vectors. Optimal-path
counts are computed by a second subset pass after minimizing the bottleneck.
"""

from fractions import Fraction as F
from math import prod, lcm, factorial
from pathlib import Path
import csv


def parameters(d):
    n = 2 * d + 1
    x = [5**j for j in range(n)]
    z = x[-1]
    derivatives = [prod(u - v for v in x if v != u) for u in x]
    scale = lcm(*derivatives)
    U = sum(1 << i for i in range(1, n, 2))
    V = sum(1 << i for i in range(0, n - 1, 2))
    # Index parity here is zero-based. Even i belongs to the positive class.
    coeff = {0: [scale // p for p in derivatives]}
    E = []
    for family in (0, 1):
        c = [0]
        for j in range(1, d + 1):
            increase = j**2 if j % 2 != family else (j - 1) ** 2
            c.append(c[-1] + increase)
            row = coeff.setdefault(c[-1], [0] * n)
            for i in range(family, n - 1, 2):
                row[i] += scale // abs(derivatives[i]) * (z - x[i]) ** j
        E.append(c)
    assert min(coeff[0]) > 0 and all(min(row) >= 0 for row in coeff.values())
    return x, coeff, U, V, E


def verify_moments(d):
    x, coeff, U, V, E = parameters(d)
    n = len(x)
    total = (1 << n) - 1
    lines = {}
    for S in range(1, total):
        complement = [i for i in range(n) if not S & (1 << i)]
        roots = [x[i] for i in range(n) if S & (1 << i)]
        p = [prod(x[i] - v for v in roots) for i in complement]
        found = []
        q = len(complement) - 1
        for j in range(q + 1):
            for degree in sorted(coeff):
                if sum(coeff[degree][i] * value for i, value in zip(complement, p)):
                    found.append((degree, j))
                    break
            p = [x[i] * value for i, value in zip(complement, p)]
        if (S & U) == U or (S & V) == V:
            family = 0 if (S & U) == U else 1
            expected = [(E[family][h], q - h) for h in range(q + 1)]
        else:
            expected = [(0, 0)]

        # Coordinatewise minima characterize the whole lower envelope here.
        def undominated(points):
            return {
                (a, b)
                for a, b in points
                if not any(c <= a and e <= b and (c, e) != (a, b) for c, e in points)
            }

        assert undominated(found) == undominated(expected)
        lines[S] = undominated(found)
    return lines, U, V, max(coeff)


def predecessors(S):
    remaining = S
    while remaining:
        bit = remaining & -remaining
        yield S ^ bit
        remaining ^= bit


def optimize(d, lines, U, V, lam):
    # Multiply by the denominator of lambda to use integer costs throughout.
    n = 2 * d + 1
    total = (1 << n) - 1
    maxima = [0] * (n + 1)
    bonus = [0] * (total + 1)
    for S, candidates in lines.items():
        bonus[S] = min(c * lam.denominator + j * lam.numerator for c, j in candidates)
        k = S.bit_count()
        maxima[k] = max(maxima[k], bonus[S])
    loss = [maxima[S.bit_count()] - val for S, val in enumerate(bonus)]
    best = [0] * (total + 1)
    for S in range(1, total + 1):
        best[S] = max(loss[S], min(best[T] for T in predecessors(S)))
    threshold = best[total]
    # Count complete paths from the full mask down to budget d. Each d-set
    # has d! unrestricted lower prefixes, since the d-1 lower costs vanish.
    paths = [0] * (total + 1)
    paths[total] = 1
    for S in range(total, 0, -1):
        if not paths[S] or S.bit_count() <= d:
            continue
        for T in predecessors(S):
            if loss[T] <= threshold:
                paths[T] += paths[S]
    counts = {
        S: paths[S] * factorial(d) for S in lines if S.bit_count() == d and paths[S]
    }
    assert set(counts) <= {U, V}
    assert all(v == factorial(d) * factorial(d + 1) for v in counts.values())
    label = ("U" if U in counts else "") + ("V" if V in counts else "")
    return F(threshold, lam.denominator), label, sum(counts.values())


def run(d):
    lines, U, V, degree = verify_moments(d)
    # Include every internal event (square, zero of partial difference,
    # or tie) and a representative between events.
    events = sorted(
        {v for j in range(1, d + 1) for v in (j * j, j * (j - 1), j * j - 1) if v > 0}
    )
    samples = {F(v) for v in events}
    samples.update(F(a + b, 2) for a, b in zip([0] + events, events))
    samples.add(F(events[-1] + 1))
    for lam in sorted(samples):
        cost, label, count = optimize(d, lines, U, V, lam)
        j = next((i for i in range(1, d + 1) if lam <= i * i), d)
        active = min(F(j), lam - j * (j - 1))
        pos, neg = (max(F(max(0, j - 2)), active), F(j - 1))
        if j % 2 == 0:
            pos, neg = neg, pos
        assert cost == min(pos, neg)
        expected = "U" if pos > neg else "V" if neg > pos else "UV"
        assert label == expected
        yield [2 * d + 1, degree, str(lam), str(cost), label, count, len(lines)]


def terminal(g):
    n = g * (g + 3) // 2 + 1
    x = [5**i for i in range(n)]
    total = (1 << n) - 1
    T = prod(x[i] - x[k] for i in range(n) for k in range(i))
    B = 2 * n * T + 1
    sizes = list(range(g + 1, 1, -1))
    bins = [[], []]
    for j, size in enumerate(sizes):
        min(bins, key=len).extend([j] * size)
    group = [-1] * n
    for parity, chunk in enumerate(sorted(bins, key=len, reverse=True)):
        for k, j in enumerate(chunk):
            group[2 * k + parity] = j
    extra = g
    for i in range(n):
        if group[i] < 0:
            group[i] = extra
            extra += 1
    masks = [sum(1 << i for i in range(n) if group[i] == j) for j in range(g)]
    base = [B**j for j in group]
    # Work with complements. Check the actual constant and perturbation
    # coefficients after clearing the divided-difference denominators.
    lines = {}
    for C in range(1, total):
        I = [i for i in range(n) if C & (1 << i)]
        w = [
            (-1) ** (n - 1 - i) * T // prod(x[i] - x[k] for k in I if k != i) for i in I
        ]
        q = len(I) - 1
        j = group[I[0]]
        zero = sum(v * base[i] for v, i in zip(w, I))
        if q == 0 or any(group[i] != j for i in I):
            assert zero
            lines[C] = [(0, 0)]
        else:
            assert not zero
            vals = [sum(v * x[i] ** h for v, i in zip(w, I)) for h in range(q + 1)]
            assert not any(vals[:-1]) and vals[-1]
            lines[C] = [(0, q)]
            if j < g - 1:
                assert sum(v * x[i] ** n for v, i in zip(w, I))
                lines[C].append((3**j, 0))
    cuts = [F(2 * 3**j, g - j - 1) for j in range(g - 1)]
    samples = sorted(
        cuts + [(a + b) / 2 for a, b in zip([F(0)] + cuts, cuts)] + [cuts[-1] + 1]
    )
    for lam in samples:
        num, den = lam.numerator, lam.denominator
        maxima = [0] * (n + 1)
        bonus = [0] * (total + 1)
        for C, candidates in lines.items():
            bonus[C] = min(a * den + b * num for a, b in candidates)
            maxima[C.bit_count()] = max(maxima[C.bit_count()], bonus[C])
        losses = [maxima[C.bit_count()] - v for C, v in enumerate(bonus)]
        best = [0] * (total + 1)
        for C in range(1, total + 1):
            best[C] = max(losses[C], min(best[A] for A in predecessors(C)))
        L = best[total]
        before = [0] * (total + 1)
        before[0] = 1
        for C in range(1, total + 1):
            if losses[C] <= L:
                before[C] = sum(before[A] for A in predecessors(C))
        after = [0] * (total + 1)
        after[total] = 1
        for C in range(total, 0, -1):
            if after[C]:
                for A in predecessors(C):
                    if losses[A] <= L:
                        after[A] += after[C]
        j = sum(cut < lam for cut in cuts)
        goals = [j, j + 1] if lam in cuts else [j]
        values = [
            min((size - 1) * num, 3**i * den) if i < g - 1 else num
            for i, size in enumerate(sizes)
        ]
        identified = 0
        for i in goals:
            assert (
                max([0] + values[:i] + [v - 3**i * den for v in values[i + 1 :]]) == L
            )
            count = factorial(sizes[i]) * factorial(n - sizes[i])
            assert before[masks[i]] * after[masks[i]] == count
            identified += count
        assert before[total] == after[0] >= identified
        if lam not in cuts:
            assert identified == before[total]
        label = "+".join(f"C{i+1}" for i in goals)
        if identified < before[total]:
            label += "+other"
        yield [
            n,
            3 ** (g - 2),
            str(lam),
            str(F(L, den)),
            label,
            before[total],
            len(lines),
        ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    with Path("changes.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "construction",
                "sites",
                "degree",
                "lambda",
                "optimal_loss",
                "optimal_families",
                "optimal_permutations",
                "proper_nonempty_subsets",
            ]
        )
        for d in range(2, 8):
            rows = list(run(d))
            writer.writerows(["alternating"] + row for row in rows)
            print(
                f"d={d}, n={2*d+1}, degree={rows[0][1]}, subsets={rows[0][-1]}, samples={len(rows)}"
            )

        for g in range(2, 5):
            rows = list(terminal(g))
            writer.writerows(["terminal"] + row for row in rows)
            print(
                f"g={g}, n={rows[0][0]}, degree={rows[0][1]}, subsets={rows[0][-1]}, samples={len(rows)}"
            )
