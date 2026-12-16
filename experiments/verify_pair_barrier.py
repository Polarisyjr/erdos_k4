"""Enumerate actual lines of the trace example, then inspect row-pair graphs."""
from collections import defaultdict
from itertools import combinations, product
from verify_b3_local import field


def check(q):
    _, mul = field(q)
    kset = range(q)
    square = [mul(x, x) for x in kset]
    inv = {i: next(j for j in kset if mul(i, j) == 1) for i in kset if i}

    def trace(x):
        total = 0
        for _ in range(q.bit_length()-1):
            total ^= x
            x = square[x]
        return total

    theta = next(x for x in kset if trace(x) == 1)
    mask = [x for x in kset if not trace(mul(theta, x))]
    assert len(mask) == q//2

    def at(line, x):
        a, k, u, e = line
        b = square[k] ^ mul(a, k)
        return x, u ^ mul(a, x), k ^ mul(square[a], x), e ^ mul(b, x)

    def witness(h, s):
        c = mul(mul(h, h ^ s), inv[s])
        step = next(t for t in kset if t and mul(c, t) in mask)
        point = (mul(mul(h, step), inv[s]), 0, 0, 0)
        vertices, lines = [], []
        for a in (0, h, s, h ^ s):
            vertices.append(point)
            x, y, z, height = point
            u, k = y ^ mul(a, x), z ^ mul(square[a], x)
            assert u in mask
            e = height ^ mul(square[k] ^ mul(a, k), x)
            line = (a, k, u, e)
            lines.append(line)
            assert at(line, x) == point
            point = at(line, x ^ step)
        assert point == vertices[0] and len(set(vertices)) == 4
        return lines

    cycles = [witness(h, s) for h in inv for s in inv if h != s]
    required = {a: k for a, k, u, e in cycles[0]}
    through = defaultdict(dict)
    count = 0
    for a in kset:
        offsets = {square[k] ^ mul(a, k): k for k in kset}
        if a in required:
            k = required[a]
            offsets[square[k] ^ mul(a, k)] = k
        for k, u, e in product(offsets.values(), mask, kset):
            line = (a, k, u, e)
            count += 1
            for x in kset:
                lines = through[at(line, x)]
                assert a not in lines
                lines[a] = line
    assert 4*count == q**4 + q**3
    adj = defaultdict(set)
    for lines in through.values():
        for a, c in combinations(sorted(lines), 2):
            adj[lines[a], c].add(lines[c])
    seen = set()
    for (line, c), neighbors in adj.items():
        for left, right in combinations(sorted(neighbors), 2):
            pair = (line[0], left, right)
            assert pair not in seen
            seen.add(pair)
    assert all(through[at(line, 0)][line[0]] == line for line in cycles[0])
    print(f'q={q}: {count} lines, no two-row C4, {len(cycles)} four-row witness choices checked')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for size in (4, 8, 16):
        check(size)
