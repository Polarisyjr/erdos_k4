"""Check assigned-center collision bounds on finite greedy families."""
from collections import Counter
from itertools import combinations
from random import Random

from lines_fq4 import LineSpace, greedy_search


def choose2(n):
    return n*(n-1)//2


def check(lines, rng):
    meets = {}
    for i, j in combinations(range(len(lines)), 2):
        common = lines[i] & lines[j]
        if common:
            meets[i, j] = next(iter(common))
    triangles = sum(1 for i,j,k in combinations(range(len(lines)),3)
                    if (i,j) in meets and (i,k) in meets and (j,k) in meets
                    and meets[i,j] != meets[i,k])
    assert triangles <= len(meets)
    support = sorted(set.union(*lines))
    seen = 0
    for _ in range(40):
        centers = set(rng.sample(support, rng.randint(1, len(support))))
        choices = {i: rng.choice(sorted(line & centers))
                   for i, line in enumerate(lines) if line & centers}
        bends = Counter()
        for (i,j), x in meets.items():
            if i in choices and j in choices and x not in (choices[i], choices[j]):
                assert choices[i] != choices[j]
                bends[tuple(sorted((choices[i], choices[j])))] += 1
        degrees = Counter(x for i, a in choices.items() for x in lines[i] if x != a)
        assert sum(bends.values()) == sum(map(choose2, degrees.values()))
        collisions = sum(map(choose2, bends.values()))
        assert collisions <= 3 * triangles  # unordered endpoints
        seen += collisions
    return seen


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for q, dim in [(3, 3), (5, 3), (3, 4)]:
        space = LineSpace.build(q, dim)
        collisions = 0
        for seed in range(5):
            _, family = greedy_search(space, trials=1, seed=seed)
            collisions += check([set(space.line_pts[i]) for i in family], Random(seed))
        assert collisions > 0
        print(f'F_{q}^{dim}: 200 assignments passed, {collisions} collisions')
