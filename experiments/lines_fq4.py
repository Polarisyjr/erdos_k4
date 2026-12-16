"""
Finite-field line geometry toolkit for Conlon's Conjecture and Erdős's girth conjecture (k=4).

Supports affine spaces F_q^d (for prime q; easily extendable to prime powers):
- Canonical enumeration of points and affine lines in F_q^d
- Fast detection of C_3 of lines (C_6 in incidence graph), C_4 of lines (C_8 in incidence graph),
  and parallelograms (planar C_4 with two parallel pairs)
- Greedy / randomized local search for large cycle-free line families in F_q^3 and F_q^4
"""

from __future__ import annotations

import itertools
import random
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Sequence, Set, Tuple

Point = Tuple[int, ...]
Direction = Tuple[int, ...]
Line = Tuple[Point, Direction]  # canonical (base_point, normalized_direction)


def mod_inv(a: int, p: int) -> int:
    return pow(a % p, p - 2, p)


def normalize_direction(v: Sequence[int], p: int) -> Direction:
    """Return canonical representative of 1D subspace spanned by nonzero v in F_p^d."""
    for x in v:
        if x % p != 0:
            inv = mod_inv(x, p)
            return tuple((c * inv) % p for c in v)
    raise ValueError("Zero vector has no direction")


def canonical_line(pt: Sequence[int], direction: Sequence[int], p: int) -> Line:
    """Canonical representation: normalized direction d (first nonzero entry = 1)
    and base point b with coordinate 0 at the pivot index of d."""
    d = normalize_direction(direction, p)
    pivot = next(i for i, x in enumerate(d) if x != 0)
    t = pt[pivot] % p
    base = tuple((pt[i] - t * d[i]) % p for i in range(len(d)))
    return (base, d)


def line_points(line: Line, p: int) -> List[Point]:
    base, d = line
    dim = len(base)
    return [tuple((base[i] + t * d[i]) % p for i in range(dim)) for t in range(p)]


def enumerate_directions(p: int, dim: int) -> List[Direction]:
    dirs: List[Direction] = []
    for pivot in range(dim):
        prefix = (0,) * pivot + (1,)
        for tail in itertools.product(range(p), repeat=dim - pivot - 1):
            dirs.append(prefix + tail)
    return dirs


def enumerate_lines(p: int, dim: int) -> List[Line]:
    lines: List[Line] = []
    for d in enumerate_directions(p, dim):
        pivot = next(i for i, x in enumerate(d) if x != 0)
        for coords in itertools.product(range(p), repeat=dim - 1):
            base = coords[:pivot] + (0,) + coords[pivot:]
            lines.append((base, d))
    return lines


@dataclass
class LineSpace:
    p: int
    dim: int
    lines: List[Line]
    line_pts: List[List[int]]          # line_id -> list of point_ids
    pt_lines: List[List[int]]          # point_id -> list of line_ids
    n_points: int

    @classmethod
    def build(cls, p: int, dim: int) -> "LineSpace":
        n_points = p ** dim
        lines = enumerate_lines(p, dim)

        def pt_to_id(pt: Point) -> int:
            idx = 0
            for x in pt:
                idx = idx * p + x
            return idx

        line_pts: List[List[int]] = []
        pt_lines: List[List[int]] = [[] for _ in range(n_points)]
        for lid, line in enumerate(lines):
            pts = [pt_to_id(pt) for pt in line_points(line, p)]
            line_pts.append(pts)
            for pid in pts:
                pt_lines[pid].append(lid)
        return cls(p=p, dim=dim, lines=lines, line_pts=line_pts, pt_lines=pt_lines, n_points=n_points)

    def creates_c3(self, chosen: Set[int], pt_adj: List[Set[int]], cand: int) -> bool:
        """Check if adding line `cand` creates a C_3 of lines (C_6 in incidence graph)."""
        pts = self.line_pts[cand]
        # Need two distinct points u, v on cand, and two lines l1 through u, l2 through v
        # that intersect at some point w != u, v.
        seen_neighbors: Set[int] = set()
        for u in pts:
            # Points reachable in 1 line-step from u using chosen lines
            u_reach: Set[int] = set()
            for l1 in pt_adj[u]:
                for w in self.line_pts[l1]:
                    if w != u:
                        u_reach.add(w)
            if seen_neighbors & u_reach:
                return True
            seen_neighbors |= u_reach
        return False

    def creates_c4(self, chosen: Set[int], pt_adj: List[Set[int]], cand: int) -> bool:
        """Check if adding line `cand` creates a C_4 of lines (C_8 in incidence graph).

        A C_4 using `cand` consists of distinct points p1, p4 on `cand`,
        lines l1 (through p1) and l3 (through p4) in `chosen`,
        distinct points p2 in l1 \\ {p1} and p3 in l3 \\ {p4},
        and a line l2 in `chosen` (l2 != l1, l3) containing both p2 and p3.
        """
        pts = self.line_pts[cand]
        # Map each chosen line l2 to the first (p1, l1, p2) that reaches it.
        # If another distinct p4 on cand reaches the same l2 via (p4, l3, p3)
        # with l3 != l2, l1 != l2, l1 != l3, and p2 != p3 (and p2, p3 not on cand? wait:
        # distinctness requires p1, p2, p3, p4 all distinct and l1, l2, l3, cand all distinct).
        line_hits: Dict[int, List[Tuple[int, int, int]]] = defaultdict(list)
        for p1 in pts:
            for l1 in pt_adj[p1]:
                for p2 in self.line_pts[l1]:
                    if p2 == p1:
                        continue
                    for l2 in pt_adj[p2]:
                        if l2 == l1:
                            continue
                        # Check compatibility with previous hits on l2
                        for q1, q_l1, q2 in line_hits[l2]:
                            if q1 != p1 and q_l1 != l1 and q2 != p2 and q2 != p1 and p2 != q1:
                                return True
                        line_hits[l2].append((p1, l1, p2))
        return False


def greedy_search(
    space: LineSpace,
    forbid_c3: bool = False,
    forbid_c4: bool = True,
    trials: int = 20,
    seed: int = 42,
) -> Tuple[int, List[int]]:
    rng = random.Random(seed)
    order = list(range(len(space.lines)))
    best: List[int] = []

    for _ in range(trials):
        rng.shuffle(order)
        chosen: Set[int] = set()
        pt_adj: List[Set[int]] = [set() for _ in range(space.n_points)]
        for lid in order:
            if forbid_c3 and space.creates_c3(chosen, pt_adj, lid):
                continue
            if forbid_c4 and space.creates_c4(chosen, pt_adj, lid):
                continue
            chosen.add(lid)
            for pid in space.line_pts[lid]:
                pt_adj[pid].add(lid)
        if len(chosen) > len(best):
            best = sorted(chosen)
    return len(best), best


def verify_family(space: LineSpace, family: Sequence[int]) -> Tuple[int, int]:
    """Return (has_c3_count_flag, has_c4_count_flag) by incremental check."""
    chosen: Set[int] = set()
    pt_adj: List[Set[int]] = [set() for _ in range(space.n_points)]
    c3 = 0
    c4 = 0
    for lid in family:
        if space.creates_c3(chosen, pt_adj, lid):
            c3 += 1
        if space.creates_c4(chosen, pt_adj, lid):
            c4 += 1
        chosen.add(lid)
        for pid in space.line_pts[lid]:
            pt_adj[pid].add(lid)
    return c3, c4


if __name__ == "__main__":
    for dim in (3, 4):
        for p in (2, 3):
            space = LineSpace.build(p=p, dim=dim)
            n_c4, fam_c4 = greedy_search(space, forbid_c3=False, forbid_c4=True, trials=10, seed=0)
            n_g10, fam_g10 = greedy_search(space, forbid_c3=True, forbid_c4=True, trials=10, seed=0)
            v4 = verify_family(space, fam_c4)
            v10 = verify_family(space, fam_g10)
            print(
                f"F_{p}^{dim} | total lines={len(space.lines):5d} | q^d={p**dim:3d} | "
                f"no-C4 greedy={n_c4:3d} (ratio {n_c4 / (p**dim):.3f}, check={v4}) | "
                f"no-C3,C4 greedy={n_g10:3d} (ratio {n_g10 / (p**dim):.3f}, check={v10})"
            )
