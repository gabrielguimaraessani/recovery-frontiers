"""Directional radii via finite linear programs. No interval guarantees.

The small designs are also checked in the original harmonic basis.
"""

import numpy as np
from scipy.optimize import linprog
import csv
from math import pi, sqrt


def lp(M):
    q = M.shape[1]
    z = linprog(
        np.r_[np.zeros(q - 1), -1.0],
        A_ub=np.vstack([M, -M]),
        b_ub=np.ones(2 * len(M)),
        bounds=[(-1, 1)] * (q - 1) + [(0, None)],
        method="highs",
    )
    assert z.success and max(abs(M @ z.x)) < 1.0000002
    return z.x[-1]


def direct(x, d, phi):
    theta = 2 * pi * x[:, None] * np.arange(1, d)
    mat = np.column_stack(
        [np.cos(theta) - 1, np.sin(theta), np.cos(2 * pi * x * d + phi) - np.cos(phi)]
    )
    result = linprog(
        np.r_[np.zeros(2 * d - 2), -1.0],
        A_ub=np.vstack([mat, -mat]),
        b_ub=np.ones(2 * len(mat)),
        bounds=[(None, None)] * (2 * d - 2) + [(0, None)],
        method="highs",
    )
    assert result.success
    return result.x[-1]


def run(m, a):
    q = 2 * m + 1
    alpha = 2 / (m + sqrt(m * (m + 2)))
    delta = 1 / (q * (m + 1 / (2 + alpha)) + m)
    shift = (q + 1) * delta / 2
    i = np.arange(q + a + 1)
    x = ((2 * i % q) / q + i * delta / q) % 1
    logprod = np.r_[0, np.cumsum(np.log(2 * np.sin(pi * np.minimum(x[1:], 1 - x[1:]))))]
    order = np.argsort(np.argsort(x[:q]))
    signs = (-1.0) ** order
    D = signs * np.exp(logprod[:q] + logprod[q - 1 :: -1])
    j = np.arange(a + 1)
    L = signs[j] * np.exp(logprod[q : q + a + 1] - logprod[: a + 1])
    # First-grid anchor fixed at zero. Remaining q-1 entries in [-1,1].
    mat = L[:, None] / (
        2 * np.sin(pi * ((x[j, None] - x[None, 1:q]) + delta)) * D[None, 1:q]
    )
    for label, phi in [
        ("real", 0),
        ("imag", pi / 2),
        ("diagonal", pi / 4),
        ("balanced", -pi * (shift + a * alpha / 3)),
    ]:
        f = np.sin(phi + pi * (j * alpha + shift))
        pred = m / (2 * pi * max(abs(f) / (2 - (j == 0))))
        factor = lp(np.column_stack([mat, pred * L * f]))
        actual = pred * factor
        if m <= 32:
            check = direct(x[1:], m + 1, phi)
            assert abs(actual / check - 1) < 1e-7
        yield (m, q, a, label, actual, pred, factor)


if __name__ == "__main__":
    rows = [
        r
        for m in (16, 32, 64, 128, 256, 338, 512, 1024)
        for a in (1, 2, 3, 6)
        for r in run(m, a)
    ]
    with open("mismatch.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow("m q a direction numerical_gain leading_gain ratio".split())
        out.writerows(rows)
    print("Directional LPs:", len(rows), "including 32 harmonic basis comparisons.")
