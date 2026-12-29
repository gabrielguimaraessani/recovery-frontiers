"""Round-to-nearest integer simulator and exact decision comparisons.

No overflow, no underflow except rounding to zero. Inputs and affine
preactivations are exact multiples of 1/32. No hardware floating point.
"""

import csv
from fractions import Fraction as F
from itertools import product
from math import comb

BASE = (59, 47, 25, 21, 64, 64, 64)


def evaluate(b, j):
    s = 2**b

    def rnd(num, den):
        # Integer nearest with even tie handling, including negative values.
        d, r = divmod(num, den)
        return d + int(2 * r > den or (2 * r == den and d % 2))

    def mul(x, y):
        return rnd(x * y, s)

    def sigmoid(x):
        return rnd(s * s, s + mul(x, x))

    A, B, C, D, w, z, t = [rnd(x * s, 64) for x in BASE]
    u = sigmoid(mul(t, j * (s // 32)))
    return mul(w, sigmoid(A - mul(B, u))) + mul(z, sigmoid(C + mul(D, u)))


def rational(b, j):
    r = lambda a: F(round(a * 2**b), 2**b)
    A, B, C, D, w, z, t = [r(F(x, 64)) for x in BASE]
    sig = lambda x: r(1 / r(1 + r(x * x)))
    u = sig(r(t * F(j, 32)))
    return r(r(w * sig(r(A - r(B * u)))) + r(z * sig(r(C + r(D * u)))))


def verify_original():
    # Compute the derivative Bernstein coefficients independently in SymPy.
    import sympy as sp

    u = sp.Symbol("u")
    a, b, c, d, w, z, t = [sp.Rational(x, 64) for x in BASE]
    X, Y = a - b * u, c + d * u
    R = sp.Poly(w * b * X * (1 + Y**2) ** 2 - z * d * Y * (1 + X**2) ** 2, u)
    coeff = [
        sum(R.nth(i) * comb(j, i) / comb(5, i) for i in range(j + 1)) for j in range(6)
    ]
    assert min(coeff) == sp.Rational(68715669, 1073741824)

    def f(j):
        v = 1 / (1 + sp.Rational(j * j, 1024))
        return w / (1 + (a - b * v) ** 2) + z / (1 + (c + d * v) ** 2)

    gap = min(f(j) - f(j + 1) for j in range(96))
    assert gap == sp.Rational(35937210772108733696, 703788762815513416730065)
    assert gap > sp.Rational(1, 20000) > sp.Rational(65, 8 * 2**18)


def top(v):
    return tuple(i for i, x in enumerate(v) if x == max(v))


def run(b):
    grid = [evaluate(b, j) for j in range(97)]
    assert all(F(x, 2**b) == rational(b, j) for j, x in enumerate(grid))
    rows = [i for i in range(96) if grid[i] <= grid[i + 1]]
    changed = lost = 0
    witness = ""
    for j, k in product(range(-32, 33), repeat=2):
        idx = (abs(j), abs(k), abs(32 - j - k))
        a = top([-x for x in idx])
        c = top([grid[x] for x in idx])
        if a != c:
            changed += 1
            if not witness:
                witness = f"{j} {k}"
            lost += int(not set(a) & set(c))
    assert rows or changed == 0
    assert (changed > 0) == (b < 13)
    return b, len(rows), min(rows, default=""), changed, lost, witness


if __name__ == "__main__":
    verify_original()
    with open("sharing.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(
            "bits nondecreasing_edges first_edge changed_sets disjoint_winners first_changed_numerators".split()
        )
        for b in range(5, 23):
            row = run(b)
            print(row)
            out.writerow(row)
