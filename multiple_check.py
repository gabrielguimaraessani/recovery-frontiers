"""Strict Arb certificates for multiple extra readings of one harmonic.

A candidate deletion mask is accepted only if its angular maximizer
is isolated (up to overall sign) and its entire omitted vector lies in
the open unit box. All powers, products and comparisons use ball arithmetic.
"""

from flint import arb, acb, ctx
from math import prod
import csv

ctx.prec = 192


def interval(x):
    scale = 10**8
    i = (scale * x).floor().unique_fmpz()
    assert i is not None and int(i) < scale * x < int(i) + 1

    def show(k):
        return f"{k//scale}.{k%scale:08d}"

    return show(int(i)), show(int(i) + 1)


def convergent(m, n):
    p, q, pp, qq = 0, 1, 1, 0
    for digit in [m, 2] * n:
        pp, p = p, digit * p + pp
        qq, q = q, digit * q + qq
    return p, q


def data(m, n, a):
    _, q = convergent(m, n)
    M = q + a
    assert 2 <= a < q
    alpha = 2 / (m + arb(m * (m + 2)).sqrt())
    x = [arb(0)]
    P = [arb(1)]
    for j in range(1, M + 1):
        turn = j * alpha
        whole = (turn + arb(1) / 2).floor().unique_fmpz()
        assert whole is not None
        f = turn - whole
        assert 2 * abs(f) < 1
        x.append(f)
        P.append(P[-1] * 2 * abs(f.sin_pi()))
    assert all(p > 0 for p in P)
    order = sorted(range(1, M + 1), key=lambda i: float(x[i]))
    assert all(x[i] < x[j] for i, j in zip(order, order[1:]))
    return q, x, P, order


def maximize(order, w, x):
    vectors = {j: acb(x[j]).exp_pi_i() * w[j] for j in order}
    total = -sum(vectors.values())
    scores = []
    for j in order:
        scores.append(abs(total))
        total += 2 * vectors[j]
    best = max(range(len(scores)), key=lambda i: scores[i].mid())
    assert all(scores[best] > val for i, val in enumerate(scores) if i != best)
    signs = {j: (1 if i < best else -1) for i, j in enumerate(order)}
    return 2 * scores[best], signs


def certificate(m, n, a, candidates=None):
    q, x, P, order = data(m, n, a)
    M = q + a
    baseline, _ = maximize(
        [j for j in order if j <= q + 1],
        {j: 1 / (P[j] * P[q + 1 - j]) for j in range(1, q + 2)},
        x,
    )
    full = {j: 1 / (P[j] * P[M - j]) for j in order}
    # Use one common lookup table for signed differences.
    alpha = 2 / (m + arb(m * (m + 2)).sqrt())
    angles = {d: 2 * (d * alpha).sin_pi() for d in range(1, M + 1)}

    def dist(i, j):
        return abs(angles[abs(i - j)])

    if candidates is None:
        candidates = sorted({a // 3, (a - 1) // 3})
    for b in candidates:
        omit = [h if h <= b else q + h for h in range(1, a)]
        retained = [j for j in order if j not in omit]
        assert len(retained) == q + 1
        w = {j: full[j] * prod(dist(j, k) for k in omit) for j in retained}
        gain, tau = maximize(retained, w, x)
        completions = []
        for k in omit:
            denom = full[k] * prod(dist(k, l) for l in omit if l != k)
            val = (
                sum(
                    tau[j] * w[j] * (1 if x[j] > x[k] else -1) / dist(j, k)
                    for j in retained
                )
                / denom
            )
            completions.append(abs(val))
        if all(v < 1 for v in completions):
            # Identify a strict largest absolute completion for its reported enclosure.
            idx = max(range(len(omit)), key=lambda i: completions[i].mid())
            assert all(
                completions[idx] > v for i, v in enumerate(completions) if i != idx
            )
            assert gain < baseline
            return [
                m,
                2 * n,
                q,
                (q + 1) // 2,
                a,
                a - 1,
                b,
                " ".join(map(str, omit)),
                omit[idx],
                *interval(completions[idx]),
                *interval(baseline),
                *interval(gain),
                *interval(gain / baseline),
            ]
    raise ArithmeticError((m, n, a))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with open("multiple.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            (
                "m index q degree a extra early_count omitted worst_omitted "
                "max_completion_lo max_completion_hi baseline_lo baseline_hi gain_lo gain_hi ratio_lo ratio_hi"
            ).split()
        )
        rows = []
        for m, n in [
            (32, 1),
            (64, 1),
            (128, 1),
            (256, 1),
            (338, 1),
            (512, 1),
            (1024, 1),
            (32, 2),
        ]:
            for a in list(range(3, 11)) + (
                [12, 15, 16, 21, 32, 48, 64, 80] if m == 338 else []
            ):
                row = certificate(m, n, a)
                rows.append(row)
                w.writerow(row)
                if m == 338:
                    print(*row[:7], *row[9:])
        print(len(rows), "multiple-redundancy minimax certificates.")


if __name__ == "__main__":
    main()
