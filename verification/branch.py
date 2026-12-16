"""Exact branch check for the graph-state criterion, using only integers.

A case consists of one graph and a choice of (E,C) at every site. The
Walsh index concatenates the Bell phase bits and the target Z label.
The Bell bit flips translate the input indices in the graph phase.
For each nonzero Bell branch, check the predicted support size and
equal squared moduli against the independently computed radical rank.

The first two tests run over all graph and local data choices. One
sampled flip pattern per case represents all flips up to a permutation
of Bell sign outcomes. The final three tests sample local data and
check three sampled flip patterns per case. Run with Python 3.10+,
without optimization so that the assertions execute.
"""

from dataclasses import dataclass
from itertools import combinations, product
from math import prod
from random import Random


def reduce_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def span(basis):
    points = [0]
    for b in basis:
        points += [x ^ b for x in points]
    return points


def subspaces(d):
    seen = set()
    for j in range(d + 1):
        for basis in combinations(range(1, 1 << d), j):
            if reduce_rank(basis) < j:
                continue
            key = tuple(sorted(span(basis)))
            if key not in seen:
                seen.add(key)
                yield basis


@dataclass
class Chart:
    basis: tuple
    form: tuple
    terms: tuple


def chart(basis, code):
    m = len(basis)
    rows = [0] * m
    for a in range(m):
        for b in range(a, m):
            if code & 1:
                rows[a] |= 1 << b
                rows[b] |= 1 << a
            code >>= 1
    terms = []
    for x, z in enumerate(span(basis)):
        phase = 0
        for a, row in enumerate(rows):
            if (x >> a) & 1:
                phase += (row >> a) & 1
                phase += 2 * ((row & x) >> (a + 1)).bit_count()
        terms.append((z, phase % 4))
    return Chart(basis, tuple(rows), tuple(terms))


def charts(d):
    data = [
        chart(b, c)
        for b in subspaces(d)
        for c in range(1 << (len(b) * (len(b) + 1) // 2))
    ]
    assert len(data) == prod(1 + (1 << j) for j in range(1, d + 1))
    return data


def project_dim(data, edges, d):
    # Compute the radical projection via two separate matrix ranks.
    outrows, rows, offset = [], [], 0
    for i, map_i in enumerate(data):
        outrows.append(
            sum((b >> (d - 1)) << (a + offset) for a, b in enumerate(map_i.basis))
        )
        for a, b in enumerate(map_i.basis):
            row = map_i.form[a] << offset
            dual = b & (1 << (d - 1))
            for j in range(0, d - 1, 2):
                dual |= ((b >> j) & 1) << (j + 1)
                dual |= ((b >> (j + 1)) & 1) << j
            p = 0
            for v, map_v in enumerate(data):
                if (min(i, v), max(i, v)) in edges:
                    for c, w in enumerate(map_v.basis):
                        row |= ((dual & w).bit_count() & 1) << (p + c)
                p += len(map_v.basis)
            rows.append(row)
        offset += len(map_i.basis)
    return reduce_rank(rows + outrows) - reduce_rank(rows)


def walsh(arr):
    step = 1
    while step < len(arr):
        for block in range(0, len(arr), 2 * step):
            for i in range(block, block + step):
                a, b = arr[i], arr[i + step]
                arr[i], arr[i + step] = a + b, a - b
        step *= 2


def check(data, edges, d, flips):
    n = len(data)
    h = project_dim(data, edges, d)
    real, imag = [0] * (1 << (d * n)), [0] * (1 << (d * n))
    for tup in product(*(m.terms for m in data)):
        # Put output labels in the lowest n bits of the Walsh transform.
        x = [z >> (d - 1) for z, q in tup]
        inputs = [(z & ((1 << (d - 1)) - 1)) ^ flips[i] for i, (z, q) in enumerate(tup)]
        index = sum(v << i for i, v in enumerate(x))
        index += sum(u << (n + (d - 1) * i) for i, u in enumerate(inputs))
        phase = sum(q for z, q in tup)
        for i, j in edges:
            phase += 2 * x[i] * x[j]
            for p in range(0, d - 1, 2):
                phase += 2 * ((inputs[i] >> p) & 1) * ((inputs[j] >> (p + 1)) & 1)
                phase += 2 * ((inputs[i] >> (p + 1)) & 1) * ((inputs[j] >> p) & 1)
        (imag if phase & 1 else real)[index] = -1 if phase & 2 else 1
    walsh(real)
    walsh(imag)
    branches = 0
    for pos in range(0, len(real), 1 << n):
        sq = [real[i] ** 2 + imag[i] ** 2 for i in range(pos, pos + (1 << n))]
        if max(sq):
            branches += 1
            assert sum(sq) == max(sq) * (1 << (n - h))
            assert set(sq) <= {0, max(sq)}
            assert sum(value > 0 for value in sq) == 1 << (n - h)
    assert branches
    return branches


def graphs(n):
    links = list(combinations(range(n), 2))
    for bits in range(1 << len(links)):
        yield {e for i, e in enumerate(links) if (bits >> i) & 1}


def run():
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions execute.")
    rng = Random(71831)
    for n, d in [(3, 1), (2, 3)]:
        choices = charts(d)
        count = branches = 0
        for edges in graphs(n):
            for data in product(choices, repeat=n):
                count += 1
                # For fixed flips the Bell signs range freely. Changing
                # flips adds a linear term to the graph phase and permutes
                # these results. Choose a different flip pattern each case.
                flips = [rng.randrange(1 << (d - 1)) for _ in data]
                branches += check(data, edges, d, flips)
        print(
            f"n={n}, k={(d-1)//2}, {count:,} complete data cases, {branches:,} positive branches"
        )
    for n, d, trials in [(3, 3, 100), (4, 3, 40), (2, 5, 40)]:
        choices = charts(3)
        graphs_n = list(graphs(n))
        count = branches = 0
        for _ in range(trials):
            edges = rng.choice(graphs_n)
            if d == 3:
                data = rng.choices(choices, k=n)
            else:
                data = []
                for i in range(n):
                    m = rng.randrange(d + 1)
                    basis = ()
                    while len(basis) < m:
                        trial = basis + (rng.randrange(1, 1 << d),)
                        if reduce_rank(trial) == len(trial):
                            basis = trial
                    data.append(chart(basis, rng.randrange(1 << (m * (m + 1) // 2))))
            count += 1
            for _ in range(3):
                flips = [rng.randrange(1 << (d - 1)) for _ in data]
                branches += check(data, edges, d, flips)
        print(
            f"n={n}, k={(d-1)//2}, {count:,} sampled data cases, {branches:,} positive branches"
        )


if __name__ == "__main__":
    run()
