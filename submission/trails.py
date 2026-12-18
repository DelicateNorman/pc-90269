"""Compare completed expansions with direct counts of trails, including multigraphs."""

from itertools import combinations
from collections import defaultdict

assert __debug__


def test(n, edges):
    m = len(edges)
    at = [0] * n
    for i, (a, b) in enumerate(edges):
        at[a] |= 1 << i
        at[b] |= 1 << i
    # Forward traversal; a directed choice is forced by the current endpoint.
    layer = {(0, 0): 1}
    counts = {}
    for length in range(m + 1):
        nxt = defaultdict(int)
        for (here, s), count in layer.items():
            if here == 1:
                counts[s] = count
            left = at[here] & ~s
            while left:
                e = left & -left
                a, b = edges[e.bit_length() - 1]
                nxt[here ^ a ^ b, s | e] += count
                left ^= e
        layer = nxt
    # Independently test reachability and parity of every nonempty support.
    tight = 0
    for s in range(1, 1 << m):
        used = [v for v in range(n) if at[v] & s]
        odd = [v for v in used if (at[v] & s).bit_count() % 2]
        if odd != [0, 1]:
            assert s not in counts
            continue
        seen = {0}
        for _ in range(n):
            for j, (a, b) in enumerate(edges):
                if (s >> j) & 1 and (a in seen or b in seen):
                    seen.update((a, b))
        if len(seen) != len(used):
            assert s not in counts
            continue
        g = s.bit_count() - len(used) + 1
        assert counts[s] >= 2**g
        if g > 0 and counts[s] == 2**g:
            tight += 1
    for reverse in (True, False):
        found = set()

        def branch(sources, live, s, h):
            if not sources:
                assert s not in found and counts[s] >= 2**h
                found.add(s)
                return
            v = (max if reverse else min)(sources - {1})
            avail = at[v] & live
            a = avail
            while a:
                if a.bit_count() % 2:
                    Q = sources - {v}
                    for j, (i, k) in enumerate(edges):
                        if a >> j & 1:
                            Q ^= {i ^ k ^ v}
                    branch(Q, live ^ avail, s | a, h + a.bit_count() // 2)
                a = (a - 1) & avail

        branch({0, 1}, (1 << m) - 1, 0, 0)
        print(
            n,
            m,
            reverse,
            "supports",
            len(counts),
            "tight with cycle",
            tight,
            "histories",
            len(found),
        )
    return tight


assert (
    sum(
        test(n, list(combinations(range(n), 2)) * r)
        for n, r in [(5, 1), (6, 1), (4, 2), (3, 4), (2, 9)]
    )
    > 0
)
