"""Integer/rational proof of the star estimates. No data files or nonstandard packages."""

from fractions import Fraction as F
from math import factorial as fac

assert __debug__
x = F(7, 10)
T = F(1200, 421)
alpha = F(999, 1000)
exp = sum(x**i / fac(i) for i in range(17)) + 2 * x**17 / fac(17)


def cf(a, d, e, up, depth):
    # e = 0 is infinity. Even depth gives an upper bound.
    n = depth - 1 + int(up)
    v = 1 if n % 2 else a
    for j in range(n, 0, -1):
        m = d if j % 2 == int(up) else e
        v = (a if j % 2 else 1) + x * j * (F(max(0, m - j - 1), m) if m else 1) / v
    return 1 / v


def bound(d, e, depth=24):
    p = cf(F(19, 20), d, e, True, depth)
    q = cf(F(41, 20), d, e, False, depth)
    M = 1 / T + 30 / (11 * T * T) * (p - q)
    assert M >= 1 / T
    y = 2 * x / (3 * e) if e else F(0)
    return (T - 1 / M) * x * exp / (1 + y + y * y / 2)


def check(step=20):
    a, b = 1 / T, 1 / (T - 1)
    assert (a + b) ** 2 / (8 * a * b) < 1 / (1 + x + x * x / 3)
    assert T * x**3 * exp < 2 * alpha**3
    assert exp**4 < 3**3 and x < alpha
    lo = 3
    boxes = []
    while lo < 5000:
        hi = min(4999, lo + lo // step)
        boxes.append((bound(lo, hi), lo, hi))
        lo = hi + 1
    boxes.append((bound(5000, 0), 5000, 0))
    top, lo, hi = max(boxes)
    assert top < F(9989, 10000) < alpha
    print(
        len(boxes), "boxes; max bound <", int(top * 10**10) + 1, "/ 10^10; at", lo, hi
    )


if __name__ == "__main__":
    check()
