"""Exact tests of the register change, deterministic protocol and graph construction.

Run python3 -B verify.py with Python 3.10 or later and assertions enabled.
All tuples use cyclic factors. A phase is represented by an exponent modulo N.
"""
from itertools import product, combinations
from math import prod, gcd
from random import Random


def universe(g):
    return list(product(*(range(m) for m in g)))


def add(g, x, y, sign=1):
    return tuple((a + sign * b) % m for a, b, m in zip(x, y, g))


def dot(g, x, y, N):
    return sum(a * b * (N // m) for a, b, m in zip(x, y, g)) % N


def label_transform(g, D, q, N):
    """Start with the target vector. Extract every Pauli label, then transform.
    Exact Fourier sums by integer reduction in the cyclotomic ring.
    """
    assert N in (2, 3, 4, 6, 8, 16) and all(N % m == 0 for m in g)
    degree = {3: 2, 6: 2}.get(N, N // 2)

    def reduce_poly(terms):
        r = [0] * N
        for t in terms:
            r[t % N] += 1
        for k in range(N - 1, degree - 1, -1):
            r[k - degree] -= r[k]
            if N in (3, 6):
                r[k - 1] += r[k] if N == 6 else -r[k]
        return tuple(r[:degree])

    G = universe(g)
    P = {}
    for u in D:
        delta = {v: (q[add(g, u, v)] - q[u] - q[v]) % N for v in D}
        labels = [t for t in G if all(dot(g, t, v, N) == d for v, d in delta.items())]
        assert len(labels) * len(D) == len(G)
        for v in G:
            actual = reduce_poly(dot(g, t, v, N) for t in labels)
            if v in delta:
                assert actual == reduce_poly([delta[v]] * len(labels))
                P[u, v] = delta[v]
            else:
                assert not any(actual)
    return P


def tags(g, H, D):
    # The leading subgroup in Z/m consists of multiples of step.
    steps = [
        min([m] + [x[r] for x in H if not any(x[:r]) and x[r]]) for r, m in enumerate(g)
    ]
    tag = {x: tuple(a - a % step for a, step in zip(x, steps)) for x in D}
    assert len(set(tag.values())) == len(H)
    return tag


def qh(z):
    return sum(a * b for a, b in zip(z[::2], z[1::2]))


def B(x, y):
    return sum(z * y[i ^ 1] for i, z in enumerate(x))


def solve(A, b, p):
    m = len(A)
    rows = [list(row) + [u] for row, u in zip(A, b)]
    for i in range(m):
        j = next(j for j in range(i, m) if gcd(rows[j][i], p) == 1)
        rows[i], rows[j] = rows[j], rows[i]
        a = pow(rows[i][i], -1, p)
        rows[i] = [a * v % p for v in rows[i]]
        for j in range(m):
            if i != j:
                a = rows[j][i]
                rows[j] = [(x - a * y) % p for x, y in zip(rows[j], rows[i])]
    return [r[-1] for r in rows]


def binary(d, p):
    # Build the isometry by splitting hyperbolic planes in Q.
    w = next(w for w in (d - 2, d - 1, d) if (d // 2 - w) % 4 in (0, 1))

    def Q(t):
        return (sum(t[:w]) + sum(t) * (sum(t) - 1) // 2) % 2

    def M(x, y):
        return (sum(x) * sum(y) + sum(a * b for a, b in zip(x, y))) % 2

    basis = [[int(i == j) for j in range(d)] for i in range(d)]

    def add(x, y):
        return [a ^ b for a, b in zip(x, y)]

    # Maintain an independent basis of the orthogonal complement.
    pairs = []
    while basis:
        n = len(basis)
        # Work in the coordinates of this complement.
        left = next(
            v
            for v in product(range(2), repeat=n)
            if any(v)
            and Q([sum(a * b for a, b in zip(v, col)) % 2 for col in zip(*basis)]) == 0
        )
        u = [sum(a * b for a, b in zip(left, col)) % 2 for col in zip(*basis)]
        j = left.index(1)
        basis[j] = u
        second = next(i for i in range(n) if M(u, basis[i]))
        v = basis[second]
        if Q(v):
            v = add(v, u)
        pairs.extend([u, v])

        def perp(x):
            return [(a ^ (M(x, v) * b) ^ (M(x, u) * c)) for a, b, c in zip(x, u, v)]

        basis = [perp(x) for i, x in enumerate(basis) if i not in (j, second)]
    # Coordinates of the unit vectors in this hyperbolic basis.
    V = [
        [M(list(e), pairs[i ^ 1]) for i in range(d)]
        for e in ([int(i == j) for j in range(d)] for i in range(d))
    ]
    m = 2
    while m < p:
        E = [[0] * d for _ in range(d)]
        for j, col in enumerate(V):
            E[j][j] = ((int(j < w) - qh(col)) // m) % 2
            for i in range(j):
                E[i][j] = ((1 - B(V[i], col)) // m) % 2
        # A = (I+11^T) E, columns of V(I+m A)
        V = [
            [
                (col[r] + m * sum(V[i][r] for i in range(d) if (sum(e) - e[i]) % 2))
                % (2 * m)
                for r in range(d)
            ]
            for col, e in zip(V, zip(*E))
        ]
        m *= 2
    return V


def odd(d, p):
    k = d // 2
    u, v = next(
        (u, v) for u, v in product(range(p), repeat=2) if (u * u + v * v + 1) % p == 0
    )

    def change(x):
        pos = [sum(x)] + list(x[:-2])
        neg = [x[-2]] if k % 2 else []
        if k % 2 == 0:
            pos.append(x[-2])
        while len(pos) > k:
            a, b = pos.pop(), pos.pop()
            neg.extend([a * u - b * v, a * v + b * u])
        return [
            a % p for x, y in zip(pos, neg) for a in (x + y, (x - y) * pow(2, -1, p))
        ]

    return [change([int(i == j) for j in range(d)]) for i in range(d)]


def columns(k, mods):
    d = 2 * k
    N = prod(mods)
    results = []
    for m in mods:
        V = odd(d, m) if m % 2 else binary(d, m)
        # Check invertibility independently by elimination over each local ring.
        solve(V, [1] * d, m)
        V.append(solve([[x[i ^ 1] for i in range(d)] for x in V], [1] * d, m))
        results.append(V)
    C = [
        [
            sum(W[j][i] * (N // m) * pow(N // m, -1, m) for W, m in zip(results, mods))
            % N
            for i in range(d)
        ]
        for j in range(d + 1)
    ]
    assert all(qh(c) % N == 1 for c in C[: d - 2])
    assert all(B(x, y) % N == 1 for x, y in combinations(C, 2))
    return C


def test_block(g, D, q, N, k, mods, full=False):
    """Exhaust all input tuples after the bijective basis permutation."""
    D = tuple(D)
    Q = {x: q(*x) % N for x in D}
    P = label_transform(g, D, Q, N)
    V = columns(k, mods)
    s = len(g)
    assert all(prod(mods) % m == 0 for m in g)
    r = 2 * k - s + 1
    assert r >= 0
    flag = [[x for x in D if not any(x[:i])] for i in range(s + 1)]
    info = []
    for i in range(s):
        tag = tags(g, flag[i + 1], D)
        lookup = {}
        info.append({})
        for x in D if i < s - 1 else flag[i]:
            meas = x[:i], tag[x][i + 1 :]
            assert lookup.setdefault((meas, x[i]), x) == x
            info[-1][x] = (meas, lookup[meas, x[i]])

    def add(t):
        return tuple(sum(row) % m for m, row in zip(g, zip(*t)))

    counts = {}
    corrections = {x: (2 * Q[x] - P[x, x]) % N for x in D}
    for x, y in product(D, repeat=2):
        assert (corrections[x] + corrections[y] - corrections[add((x, y))]) % N == 0
    for a in product(*([D] * (s - 1) + [flag[s - 1]])):
        outcomes = tuple(f[x][0] for f, x in zip(info, a))
        z = add(a)
        sums = counts.setdefault(outcomes, set())
        assert z not in sums
        sums.add(z)
        # Row i is recovered only from its local diagonal and public readings.
        # Erase its suffix, then write z_i in place using the earlier rows.
        rows = [list(x) for x in a]
        for i in reversed(range(s)):
            row = info[i][a[i]][1]
            assert list(row[i + 1 :]) == rows[i][i + 1 :]
            for j in range(i + 1, s):
                rows[i][j] = None
            prior = sum(rows[j][i] for j in range(i))
            public = sum(outcomes[j][0][i] for j in range(i + 1, s))
            rows[i][i] = (rows[i][i] + prior + public) % g[i]
        assert tuple(rows[i][i] for i in range(s)) == z
        if full:
            # Check the cancellations for every joint Fourier outcome.
            positions = list(combinations(range(s), 2))
            for readings in product(*(range(g[j]) for i, j in positions)):
                measured = sum(
                    r * a[i][j] * (N // g[j]) for r, (i, j) in zip(readings, positions)
                )
                corrected = sum(
                    r * info[i][a[i]][1][j] * (N // g[j])
                    for r, (i, j) in zip(readings, positions)
                )
                assert (measured - corrected) % N == 0
        phase_a = sum(Q[x] - qh(v) * P[x, x] for v, x in zip(V[r:], a))
        for y in product(D, repeat=r):
            t = y + a
            U = [
                tuple(
                    sum(c * b for c, b in zip(col, row)) % m
                    for m, row in zip(g, zip(*t))
                )
                for col in zip(*V)
            ]
            actual = sum(P[x, b] for x, b in zip(U[::2], U[1::2]))
            actual += phase_a + sum(corrections[x] for x in y)
            assert (actual - Q[add(t)] - sum(Q[x] for x in y)) % N == 0
    assert all(sums == set(D) for sums in counts.values())
    if full:
        print(
            f"All {len(counts)*prod(g[j] for i,j in combinations(range(s),2)):,} transcripts passed, including Fourier readings."
        )
    print(
        f"{g}, k={k}, outputs={r+1}: {len(counts):,} prefix/cell outcomes, "
        f"{len(counts)*len(D)**(r+1):,} amplitudes."
    )


def random_graphs():
    rng = Random(20261216)
    # Simulate neighbourhood clique signs and cross terms on all binary strings.
    tested = 0
    for _ in range(32):
        n = 10
        edges = {e for e in combinations(range(n), 2) if rng.getrandbits(1)}

        def edge(i, j):
            return tuple(sorted((i, j))) in edges

        groups = [range(i, min(n, i + 3)) for i in range(0, n, 3)]
        chosen = []
        for S in groups:
            outsiders = [i for i in range(n) if i not in S]

            def works(R):
                return all(
                    sum(edge(i, v) * edge(j, v) for v in R) % 2 == edge(i, j)
                    for i, j in combinations(S, 2)
                )

            R = next(
                (v for k in range(4) for v in combinations(outsiders, k) if works(v)),
                None,
            )
            if R is None:
                break
            chosen.append(R)
        if len(chosen) < len(groups):
            continue
        for x in product((0, 1), repeat=n):
            phase = 0
            for S, R in zip(groups, chosen):

                def m(v):
                    return sum(edge(i, v) * x[i] for i in S)

                phase += sum(m(v) % 2 - m(v) for v in R)
                phase += sum(2 * x[v] * (m(v) % 2) for v in range(S.stop, n))
            assert phase % 4 == 2 * (sum(x[i] * x[j] for i, j in edges) % 2)
        tested += 1
    assert tested == 13
    print(
        f"{tested} of 32 small graphs allowed the clique synthesis. All 1,024 signs passed on each."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    for k in range(1, 9):
        for mods in [
            [2],
            [4],
            [8],
            [16],
            [256],
            [3],
            [5],
            [7],
            [9],
            [4, 3],
            [16, 9, 5],
        ]:
            columns(k, mods)
    print("88 register bases passed up to 8 copies, including mixed exponent 720.")
    test_block(
        (2, 2, 4),
        [(r % 2, t, r) for r, t in universe((4, 2))],
        lambda p, t, r: r * r + 4 * r * t,
        8,
        1,
        [4],
        full=True,
    )
    test_block(
        (4, 4, 4),
        [x for x in universe((4,) * 3) if x[0] % 2 == x[1] % 2 == x[2] % 2],
        lambda z, i, j: z * z + 2 * z * i + 2 * i * j + i * i + j * j + 2 * j,
        8,
        2,
        [4],
        full=True,
    )
    test_block(
        (2, 4, 4, 2),
        [(u % 2, u, v, w) for u, v, w in universe((4, 4, 2)) if u % 2 == v % 2],
        lambda a, u, v, b: 4 * a * b + u * u + 2 * u * v + 2 * v,
        8,
        2,
        [4],
    )
    test_block(
        (2, 3, 6),
        [(i % 2, i % 3, i) for i in range(6)],
        lambda a, b, x: 3 * a * x + 2 * b * x,
        6,
        2,
        [2, 3],
    )
    test_block((2,) * 10, [(0,) * 10, (1,) * 10], lambda *x: x[0], 4, 5, [2])
    random_graphs()
