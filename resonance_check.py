"""Depth-three exact symbolic certificates and independent raw Jacobian checks.

Uses SymPy 1.14 and Python's rational arithmetic. The polynomial tests
are short elimination identities in the displayed parameters.
The raw derivative functions are adapted from collision_check.py.
"""

import sympy as m
from fractions import Fraction as Q
from pathlib import Path
import csv

ORDER = 8


class Series:
    """Taylor coefficients in Q[t]/(t^(ORDER+1))."""

    def __init__(self, data):
        if isinstance(data, (list, tuple)):
            self.v = tuple(map(Q, data)) + (Q(0),) * (ORDER + 1 - len(data))
        elif isinstance(data, Series):
            self.v = data.v
        else:
            self.v = (Q(data),) + (Q(0),) * ORDER

    def __bool__(self):
        return any(self.v)

    def __add__(self, other):
        return Series([a + b for a, b in zip(self.v, Series(other).v)])

    __radd__ = __add__

    def __neg__(self):
        return Series([-a for a in self.v])

    def __sub__(self, other):
        return self + (-Series(other))

    def __rsub__(self, other):
        return Series(other) + (-self)

    def __mul__(self, other):
        w = Series(other).v
        return Series(
            [sum(self.v[j] * w[i - j] for j in range(i + 1)) for i in range(ORDER + 1)]
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        w = Series(other).v
        assert w[0]
        z = []
        for i, a in enumerate(self.v):
            z.append((a - sum(w[j] * z[i - j] for j in range(1, i + 1))) / w[0])
        return Series(z)


def jacobian(x, A, B, terminal):
    """Full derivative in coordinates (x[0:k], A[0:k], B[0:k], C).

    At each step y is still the old state in the row immediately below.
    The rows after the last useful update are omitted.
    """
    k = len(x)
    n = 3 * k + 1
    x = list(x) + [terminal]
    zero = terminal * 0
    V = [[zero + int(h == i) for h in range(n)] for i in (*range(k), n - 1)]
    J = []
    for j in range(n):
        J.append(V[0].copy())
        for i in range(min(k, n - 1 - j)):
            a, b = x[i], x[i + 1]
            den = 1 - B[i] * a * b
            z = (a + (1 + A[i] * a) * b) / den
            assert (1 + A[i] * a + B[i] * a * a) and (1 + A[i] * a + B[i] * a * z)
            assert 1 + A[i] * z + B[i] * z * z
            h1 = (1 + (A[i] + z * B[i]) * b) / den
            h2 = (1 + (A[i] + z * B[i]) * a) / den
            V[i] = [h1 * l + h2 * r for l, r in zip(V[i], V[i + 1])]
            V[i][k + i] += a * b / den
            V[i][2 * k + i] += a * b * z / den
            x[i] = z
    return J


def powers(M):
    """Diagonalize a matrix by invertible operations in the truncated ring."""

    def ord0(block):
        return next((j for j, v in enumerate(block.v) if v), ORDER + 1)

    def shift(block, n):
        return Series(block.v[n:])

    ee = []
    while M:
        d, i, j = min(
            (ord0(entry), i, j)
            for i, row in enumerate(M)
            for j, entry in enumerate(row)
        )
        if d > ORDER:
            raise ArithmeticError("Raise Taylor precision")
        ee.append(d)
        M[i], M[0] = M[0], M[i]
        for row in M:
            row[0], row[j] = row[j], row[0]
        R = M[0]
        A = shift(R[0], d)
        out = []
        for row in M[1:]:
            mult = shift(row[0], d) / A
            assert (mult * R[0] - row[0]).v == (Q(0),) * (ORDER + 1)
            out.append([y - mult * x for x, y in zip(R[1:], row[1:])])
        M = out
    return ee


def raw(a, b, C, ts):
    """Invert the three chart seeds and differentiate in raw coordinates."""
    s = [ts[0] / (a[0] - b[0])]
    for i in range(1, len(a)):
        u = (a[i - 1] - b[i]) / (a[i - 1] - a[i])
        v = (b[i - 1] - b[i]) / (b[i - 1] - a[i])
        s.append(ts[i] / (v - u))
    x = [(aa - bb * rr) / (1 - rr) for aa, bb, rr in zip(a, b, s)]
    return jacobian(
        x,
        [Series(-1 / m - 1 / n) for m, n in zip(a, b)],
        [Series(1 / (m * n)) for m, n in zip(a, b)],
        Series(C),
    )


s = m.Rational(1, 3)
g, h = m.symbols("g h")
f = m.factor
G = [1]
for n in range(1, 8):
    G.append(f((1 + g * (s ** (n - 1) - 1)) / (s**n - 1) * G[-1]))
P = [s - 1, (1 - g) * (s - 1) + (s * (1 - g) + g), (1 - g) * (s * (1 - g) + g)]
c = [f(sum(P[j] * G[i - j] for j in range(min(3, i + 1)))) for i in range(8)]
V, w = m.symbols("V w")


def coefs(nu):
    a = s ** (nu + 2)
    b = a / s
    U = [0] + [G[j] * w**j for j in range(5)]
    W = [1]
    C = []
    D = []

    def convol(M, N, i):
        return sum(M[j] * N[i - j] for j in range(i + 1))

    for i in range(1, 5):
        W.append(
            m.expand(
                V
                * sum((1 + h * (s**j - 1)) * W[j] * U[i - j] for j in range(i))
                / (s**i - 1)
            )
        )
    L = [a - 1] + [
        m.expand(
            (a * (1 - h) + h + (a - 1) * (1 - h)) * V * U[i]
            + (1 - h) * (a * (1 - h) + h) * V**2 * convol(U, U, i)
        )
        for i in range(1, 5)
    ]
    for i in range(5):
        C.append(
            m.expand(
                convol(W, L, i) - sum(C[j] * G[i - j] * w ** (i - j) for j in range(i))
            )
        )
        DD = (b * s**i - 1) * C[i]
        if i >= 1:
            DD += (1 - 2 * g) * w * (b * s ** (i - 1) - 1) * C[i - 1]
        if i >= 2:
            DD -= g * (1 - g) * w**2 * (b * s ** (i - 2) - 1) * C[i - 2]
        D.append(f(DD - (a - 1) * (b - 1) * c[nu + i] / c[nu] * w**i))
    return D


def symbolic(nu):
    D = coefs(nu)
    H = -m.Rational(41, 160) if nu == 2 else -m.Rational(61, 242)
    F = 26 * g**2 - 14 * g - 33
    if nu == 2:
        expected = -80 * (160 * h + 41) * V / 6561 - 1280 * F * w / (2187 * (8 * g + 7))
    else:
        D = [f(u.subs(g, -m.Rational(7, 8))) for u in D]
        expected = 484 * (-(242 * h + 61) * V + 597 * w) / 59049
    assert f(D[1] - expected) == 0
    vertical = f(D[2].subs({h: H, w: 0, V: 1}))
    assert vertical == (
        m.Rational(11011, 349920) if nu == 2 else m.Rational(74620, 2381643)
    )
    slope = m.solve(D[1].subs(w, 1), V)[0]
    polys = [f(u.subs({V: slope, w: 1})).as_numer_denom()[0] for u in D[2:]]
    # The denominator of a reduced rational expression must stay nonzero.
    for u in D[2:]:
        denom = f(u.subs({V: slope, w: 1})).as_numer_denom()[1]
        support = (8 * g + 7) * (160 * h + 41) if nu == 2 else (242 * h + 61)
        assert m.rem(m.Poly(support**8, h, g), m.Poly(denom, h, g)).is_zero
    if nu == 3:
        assert m.gcd(*polys[:2]) == 1
        return [["symbolic", "tuned gcd", 3, "1"]]
    resultants = [m.resultant(polys[0], u, h) for u in polys[1:]]
    common = m.gcd(*resultants)
    quotient = f(common / ((8 * g + 7) * F**6))
    assert quotient.is_Rational and quotient != 0
    # Real configurations attaining the cubic and quartic orders.
    bad = [0, 1, m.Rational(161, 80), m.Rational(1, 80), -m.Rational(1, 80), H]
    T = f(polys[0].subs(g, -1))
    assert m.discriminant(T, h) > 0 and resultants[0].subs(g, -1) != 0
    assert all(T.subs(h, j) != 0 for j in bad)
    L = next(
        a
        for a, b in m.factor_list(resultants[0], g)[1]
        if m.degree(a, g) == 11 and b == 1
    )
    assert m.Poly(L, g).is_irreducible
    assert all(m.gcd(L, polys[0].subs(h, j)) == 1 for j in bad)
    linear = m.subresultants(polys[0], polys[1], h)[-2]
    assert m.degree(linear, h) == 1
    assert all(m.gcd(L, m.Poly(p, h).LC()) == 1 for p in [polys[0], polys[1], linear])
    # The following gcd rules out a common zero at the node directions.
    D0 = [f(u.subs({h: H, w: 1})) for u in D]
    r = f(m.resultant(D0[2], D0[3], V))
    assert m.gcd(r.as_numer_denom()[0], F) == 1
    assert (
        f(
            D[2].subs(
                {
                    h: m.Rational(1, 240),
                    g: -m.Rational(1, 3),
                    V: m.Rational(10992, 1625),
                    w: 1,
                }
            )
        )
        != 0
    )
    rows = [
        ["symbolic", "generic resultant gcd", 2, "(8g+7)(26g^2-14g-33)^6"],
        ["symbolic", "node gcd", 2, "1"],
    ]
    for i in [-1, 1]:
        g0 = (7 + i * m.sqrt(907)) / 26
        cc = (116960 - i * 3889 * m.sqrt(907)) / 28431
        expression = vertical * V**2 - m.Rational(1210, 2187) * V + cc
        assert m.simplify(D0[2].subs(g, g0) - expression) == 0
        assert m.sign(m.discriminant(expression, V)) == i and cc != 0
        # Explicit reconstruction of both real configurations.
        a1, b1, a2, b2, a3 = (
            m.Rational(108, 121),
            m.Rational(4, 43),
            m.Integer(1),
            m.Integer(2),
            m.Rational(4, 5),
        )
        b3 = m.simplify((4 * g0 + 2) / (5 * g0 + 1))
        C = m.simplify(a3 * b3 * (1 - s) / (b3 - s * a3))
        for a, b, c in [(a1, b1, a2), (a2, b2, a3), (a3, b3, C)]:
            assert all(m.simplify(e) != 0 for e in [a, b, c, a - b, a - c, b - c])
        assert m.simplify((1 - a2 / a1) / (1 - a2 / b1) - s**4) == 0
        for a, b, c, d, ref in [(a1, b1, a2, b2, H), (a2, b2, a3, b3, g0)]:
            assert all(m.simplify(d - u) != 0 for u in (a, b))
            assert m.simplify((b - d) * (a - c) / ((a - b) * (c - d)) - ref) == 0
        assert m.simplify((1 - C / a3) / (1 - C / b3) - s) == 0
        rows.append(["symbolic", "discriminant sign", 2, str(i)])
    return rows


def example(orientation, kind):
    global ORDER
    swap = orientation == "reciprocal"
    a1, b1 = Q(243, 241), Q(3)
    b3, C = Q(-1), Q(8, 19)
    power = 6
    slope = Q(10992, 1625)
    v = [0, 1]
    contact = 1
    leakage = 1
    nu = 2
    if kind == "tangent":
        v = [0, slope]
        contact = 2
        leakage = 2
    if kind == "cubic":
        v = [0, slope, Q(-113967968129953472, 35520147685546875)]
        contact = 3
        leakage = 2
    if kind == "vertical":
        a1, b1 = Q(108, 121), Q(4, 43)
        power = 1
    if kind == "tuned":
        b3, C = Q(4, 9), Q(4, 3)
        a1, b1 = Q(729, 727), Q(3)
        nu = 3
        power = 4
    if swap:
        a1, b1 = b1, a1
        v = [-u for u in v]
    a = [a1, Q(1), Q(4, 5)]
    b = [b1, Q(2), b3]
    A = Q(1, 3) ** (nu + 2)
    R = [(1 - z / x) / (1 - z / y) for x, y, z in zip(a, b, a[1:] + [C])]
    assert R == [1 / A if swap else A, Q(1, 3), Q(1, 3)]
    expected = contact + max(2 * power - (leakage if swap else 0), power + 2 + nu)
    ORDER = expected
    out = powers(raw(a, b, C, [Series([0] * power + [1]), Series(v), Series([0, 1])]))
    assert out[-1] == expected, (kind, orientation, out, expected)
    return ["raw", orientation + " " + kind, nu, " ".join(map(str, out))]


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization")
    rows = symbolic(2) + symbolic(3)
    for orient in ("direct", "reciprocal"):
        for kind in ("regular", "tangent", "cubic", "vertical", "tuned"):
            rows.append(example(orient, kind))
    with Path("resonance.csv").open("w", newline="") as stream:
        dest = csv.writer(stream)
        dest.writerow(["method", "test", "nu", "result"])
        dest.writerows(rows)
    print("Depth three: five symbolic records and ten exact paths.")


if __name__ == "__main__":
    main()
