"""Tests of sign averages in (5), adapted from #2628 cavity.py. Exact rationals."""

from bound import T, check as certificate
from fractions import Fraction as Q
from math import comb

assert __debug__


def walsh(values):
    f = list(values)
    m = 1
    while m < len(f):
        for i in range(0, len(f), 2 * m):
            for j in range(i, i + m):
                f[j], f[j + m] = f[j] + f[j + m], f[j] - f[j + m]
        m *= 2
    return f


def stress(d, p, b, law):
    # tanh beta=p/b implies beta >= p/b. Bound q by using p/b.
    M = 0
    for i in range(d - 1):
        v = Q((d - 2 - 2 * i) * p, b) ** 2
        M += Q(comb(d - 2, i), 2 ** (d - 2)) / (T - 1 / (1 + v + v * v / 3))
    q = T - 1 / M
    size = 2**d
    sets = range(size)
    w = walsh(law)
    e = [(b - p) ** j * (b + p) ** (d - j) for j in range(d + 1)]
    s = [p**j * b ** (d - j) for j in range(d + 1)]
    avg = [0] * size
    for mask in sets:
        obs = walsh([law[j] * e[(mask ^ j).bit_count()] for j in sets])
        avg = [v + Q(z, obs[0]) ** 2 for v, z in zip(avg, obs)]
    for u in sets:
        if u.bit_count() % 2 == 0:
            continue
        single = other = 0
        for mask in sets:
            j = mask.bit_count()
            if j % 2 == 0:
                continue
            r = (s[j] * w[mask ^ u]) ** 2
            if j == 1:
                single += r
            else:
                other += r
        assert avg[u] * w[0] ** 2 * (b * b - p * p) ** d <= size * (
            q * single + T * other
        )
    return size // 2


count = 0
for d in range(3, 8):
    n = 1 << d
    for law in [
        [1] * n,
        [1] + [0] * (n - 2) + [1],
        [int(abs(d - 2 * j.bit_count()) == d % 2) for j in range(n)],
        [1 + (min(j, n - 1 - j) ** 3 + 19) % 73 for j in range(n)],
    ]:
        for p, b in [(1, 5), (4, 9), (3, 4)]:
            count += stress(d, p, b, law)
print("sign comparisons", count)
try:
    certificate(step=12)
except AssertionError:
    print("too-coarse cover rejected")
else:
    raise RuntimeError("invalid cover passed")
