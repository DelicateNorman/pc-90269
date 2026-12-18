"""Second all-degree certificate, using a different cover and determinant recursion."""

from math import comb, factorial
from fractions import Fraction as Q

assert __debug__
X = Q(7, 10)
T = Q(1200, 421)
EXP = Q(1007, 500)
assert sum(X**i / factorial(i) for i in range(13)) + 3 * X**13 / factorial(13) < EXP


def verify(degree, M):
    j = Q(7, 15 * degree) if degree else 0
    w = X * EXP * (T - 1 / M) / (1 + j + j * j / 2)
    assert w < Q(9989, 10000)
    return w


def direct(d):
    m = d - 2
    ans = 0
    for i in range(m + 1):
        v = X * (m - 2 * i) ** 2 / d
        f = 1 / (T - 3 / (3 + 3 * v + v * v))
        ans += comb(m, i) * f
    return ans / (2**m)


def resolvent(a, lo, r, upper):
    n = 48 if upper else 47
    # continuants, top left inverse entry = minor / determinant
    p, q = 1, a
    s, t = 0, 1
    for i in range(1, n + 1):
        D = lo if (i % 2 == 1) == upper else r
        h = min(Q(i + 1, D), 1) if D else 0
        b = X * i * (1 - h)
        diag = 1 if i % 2 else a
        p, q = q, diag * q + b * p
        s, t = t, diag * t + b * s
    return t / q


def test():
    vals = []
    for d in range(3, 101):
        a = direct(d)
        vals.append(verify(d, a))
        if d < 46:
            assert a == 1 / T + Q(30, 11) / T**2 * (
                resolvent(Q(19, 20), d, d, True) - resolvent(Q(41, 20), d, d, False)
            )
    lo = 101
    while True:
        r = (106 * lo) // 100 if lo < 10000 else 0
        bounds = resolvent(Q(19, 20), lo, r, True) - resolvent(Q(41, 20), lo, r, False)
        vals.append(verify(r, 1 / T + Q(30, 11) / T**2 * bounds))
        if not r:
            break
        lo = r + 1
    print(
        "direct signs 3..100, determinant intervals",
        len(vals) - 98,
        "max bound <",
        int(max(vals) * 10**9) + 1,
        "/ 10^9",
    )


if __name__ == "__main__":
    test()
