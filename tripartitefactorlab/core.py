"""Exact small-graph laboratory for complete tripartite factors.

Model defined by this lab (the source abstract was read, not the proof):
a graph is a tuple of adjacency bitmasks.  For parts ``(r, s, t)`` with
``h = r + s + t``, a *block* is a set of ``h`` vertices that can be split
into parts of sizes ``r, s, t`` so that every cross-part pair is an edge
(a not-necessarily-induced copy of ``K_{r,s,t}``).  An ``H``-factor is a
partition of all vertices into blocks.

Key exact characterisation used by the oracle: inside a block, every
non-edge must lie inside one part, so each connected component of the
non-edge graph induced on the block must fit inside a single part.
Conversely, if the non-edge components pack into bins of sizes
``r, s, t``, the resulting parts have all cross pairs adjacent.  Hence a
block is valid iff its non-edge component sizes pack into ``(r, s, t)``.

The degree threshold quoted in the abstract of arXiv:2612.38344 is
``delta >= (1/2 + (r-2)/(2h) + eps) * n`` together with
``alpha(G) <= alpha * n`` for sufficiently large ``n`` divisible by
``h``.  This lab only censuses small ``n`` exactly; finite examples
above the asymptotic threshold without a factor do not contradict an
asymptotic statement, and are reported as finite-size effects.

Standard library only; counts are exact integers, ratios are Fraction.
"""

from __future__ import annotations

import itertools
import random
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache

Adj = tuple[int, ...]


# ---------------------------------------------------------------- graphs

def from_edges(n: int, edges) -> Adj:
    adj = [0] * n
    for a, b in edges:
        if a == b:
            raise ValueError("loop edge")
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    return tuple(adj)


def complete(n: int) -> Adj:
    full = (1 << n) - 1
    return tuple(full ^ (1 << v) for v in range(n))


def empty(n: int) -> Adj:
    return tuple(0 for _ in range(n))


def complement(adj: Adj) -> Adj:
    n = len(adj)
    full = (1 << n) - 1
    return tuple(full ^ adj[v] ^ (1 << v) for v in range(n))


def nonadj(adj: Adj) -> Adj:
    """Non-neighbour masks (excluding the vertex itself)."""
    return complement(adj)


def degrees(adj: Adj) -> tuple[int, ...]:
    return tuple(a.bit_count() for a in adj)


def delta(adj: Adj) -> int:
    return min(degrees(adj))


def edge_count(adj: Adj) -> int:
    return sum(degrees(adj)) // 2


def two_cliques(n: int, a: int) -> Adj:
    """Clique on the first ``a`` vertices, clique on the rest, no cross edges."""
    return from_edges(
        n,
        [(i, j) for i in range(n) for j in range(i + 1, n) if (i < a) == (j < a)],
    )


def two_cliques_cross(n: int, a: int, q: float, rng: random.Random) -> Adj:
    """Two cliques with each cross pair present independently with prob. ``q``.

    The independence number is always 2 (for 0 < a < n): an independent
    set takes at most one vertex from each clique.
    """
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            if (i < a) == (j < a) or rng.random() < q:
                edges.append((i, j))
    return from_edges(n, edges)


def join_split(s: int, r1: int, r2: int) -> Adj:
    """Clique ``S`` joined to everything; ``R1``, ``R2`` cliques, no R1-R2 edges.

    Independence number 2 whenever both R parts are nonempty.
    """
    n = s + r1 + r2
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            gi = 0 if i < s else (1 if i < s + r1 else 2)
            gj = 0 if j < s else (1 if j < s + r1 else 2)
            if {gi, gj} != {1, 2}:
                edges.append((i, j))
    return from_edges(n, edges)


def complete_multipartite(sizes) -> Adj:
    part: list[int] = []
    for idx, sz in enumerate(sizes):
        part += [idx] * sz
    n = len(part)
    return from_edges(
        n, [(i, j) for i in range(n) for j in range(i + 1, n) if part[i] != part[j]]
    )


def circulant(n: int, d: int) -> Adj:
    """Cycle power: i adjacent to i+-1..i+-d (mod n).  Degree min(2d, n-1)."""
    edges = set()
    for i in range(n):
        for k in range(1, d + 1):
            j = (i + k) % n
            if i != j:
                edges.add((min(i, j), max(i, j)))
    return from_edges(n, edges)


def random_graph(n: int, p: float, rng: random.Random) -> Adj:
    return from_edges(
        n,
        [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p],
    )


def delete_random_edges(n: int, k: int, rng: random.Random) -> Adj:
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    deleted = set(rng.sample(pairs, k))
    return from_edges(n, [e for e in pairs if e not in deleted])


def complement_disjoint_cliques(sizes) -> Adj:
    """Complement of a disjoint union of cliques (complete multipartite).

    Kept as a named alias because the parametrisation by complement
    clique sizes is how alpha = max(sizes) is read off.
    """
    return complete_multipartite(sizes)


# ------------------------------------------------------------- invariants

def alpha_number(adj: Adj) -> int:
    """Exact independence number: max clique of the complement (branch&bound)."""
    comp = complement(adj)
    n = len(adj)
    best = 0

    def expand(cand: int, size: int) -> None:
        nonlocal best
        while cand:
            if size + cand.bit_count() <= best:
                return
            v = (cand & -cand).bit_length() - 1
            expand(cand & comp[v], size + 1)
            cand &= ~(1 << v)
        if size > best:
            best = size

    expand((1 << n) - 1, 0)
    return best


def threshold(parts) -> Fraction:
    """Asymptotic degree threshold 1/2 + (r-2)/(2h) from the abstract."""
    r = min(parts)
    h = sum(parts)
    return Fraction(1, 2) + Fraction(r - 2, 2 * h)


# ----------------------------------------------------------------- blocks

def nonedge_component_sizes(na: Adj, mask: int) -> list[int] | None:
    """Sizes of non-edge components inside ``mask`` (None if one exceeds 9)."""
    sizes: list[int] = []
    rest = mask
    while rest:
        v = (rest & -rest).bit_length() - 1
        comp = 1 << v
        frontier = comp
        while frontier:
            nxt = 0
            f = frontier
            while f:
                x = (f & -f).bit_length() - 1
                f &= f - 1
                nxt |= na[x]
            nxt &= mask & ~comp
            comp |= nxt
            frontier = nxt
        sizes.append(comp.bit_count())
        rest &= ~comp
    return sizes


def _packable(sizes, parts) -> bool:
    sizes = sorted(sizes, reverse=True)
    if sizes and sizes[0] > max(parts):
        return False
    bins = list(parts)

    def pack(i: int) -> bool:
        if i == len(sizes):
            return True
        tried = set()
        for j in range(len(bins)):
            if bins[j] >= sizes[i] and bins[j] not in tried:
                tried.add(bins[j])
                bins[j] -= sizes[i]
                if pack(i + 1):
                    return True
                bins[j] += sizes[i]
        return False

    return pack(0)


def is_valid_block(adj: Adj, mask: int, parts=(3, 3, 3)) -> bool:
    if mask.bit_count() != sum(parts):
        return False
    sizes = nonedge_component_sizes(nonadj(adj), mask)
    return _packable(sizes, parts)


def is_valid_block_bruteforce(adj: Adj, mask: int, parts=(3, 3, 3)) -> bool:
    """Direct partition check, used to cross-validate the component oracle."""
    vs = [v for v in range(len(adj)) if mask >> v & 1]
    r, s, t = parts
    if len(vs) != r + s + t:
        return False
    for part_a in itertools.combinations(vs, r):
        rest = [v for v in vs if v not in part_a]
        for part_b in itertools.combinations(rest, s):
            part_c = [v for v in rest if v not in part_b]
            ok = True
            for x, y in itertools.chain(
                itertools.product(part_a, part_b),
                itertools.product(part_a, part_c),
                itertools.product(part_b, part_c),
            ):
                if not (adj[x] >> y & 1):
                    ok = False
                    break
            if ok:
                return True
    return False


_SUBSET_CACHE: dict[tuple[int, int], list[int]] = {}


def _subsets(n: int, h: int) -> list[int]:
    key = (n, h)
    if key not in _SUBSET_CACHE:
        _SUBSET_CACHE[key] = [
            sum(1 << v for v in comb) for comb in itertools.combinations(range(n), h)
        ]
    return _SUBSET_CACHE[key]


def valid_blocks(adj: Adj, parts=(3, 3, 3)) -> list[int]:
    """All block masks, by enumerating h-subsets (feasible for n <= ~20)."""
    na = nonadj(adj)
    cap = max(parts)
    out = []
    for mask in _subsets(len(adj), sum(parts)):
        # Inline non-edge component sizes with early exit over the cap:
        # a component larger than the largest part can never pack.
        sizes: list[int] = []
        rest = mask
        ok = True
        while rest:
            v = (rest & -rest).bit_length() - 1
            comp = 1 << v
            frontier = comp
            while frontier:
                nxt = 0
                f = frontier
                while f:
                    x = (f & -f).bit_length() - 1
                    f &= f - 1
                    nxt |= na[x]
                nxt &= mask & ~comp
                comp |= nxt
                frontier = nxt
                if comp.bit_count() > cap:
                    ok = False
                    break
            if not ok:
                break
            sizes.append(comp.bit_count())
            rest &= ~comp
        if ok and _packable(sizes, parts):
            out.append(mask)
    return out


def _bits(mask: int) -> list[int]:
    out = []
    while mask:
        v = (mask & -mask).bit_length() - 1
        out.append(v)
        mask &= mask - 1
    return out


def has_copy(adj: Adj, parts=(3, 3, 3)) -> bool:
    """Existence of one block via part-assignment backtracking (larger n)."""
    n = len(adj)
    # The smallest vertex of the copy lies in some part; try each part
    # size for the part containing it by permuting roles.
    for a_sz, b_sz, c_sz in set(itertools.permutations(parts)):
        for v in range(n):
            higher = ((1 << n) - 1) ^ ((1 << (v + 1)) - 1)
            for a_rest in itertools.combinations(_bits(higher), a_sz - 1):
                common = higher
                for x in (v,) + a_rest:
                    common &= adj[x]
                for x in a_rest:
                    common &= ~(1 << x)
                if common.bit_count() < b_sz + c_sz:
                    continue
                for part_b in itertools.combinations(_bits(common), b_sz):
                    rest = common
                    for x in part_b:
                        rest &= adj[x] & ~(1 << x)
                    if rest.bit_count() >= c_sz:
                        return True
    return False


# ----------------------------------------------------------------- factor

def _blocks_by_first_vertex(blocks):
    by_v: dict[int, list[int]] = defaultdict(list)
    for b in blocks:
        by_v[(b & -b).bit_length() - 1].append(b)
    return by_v


def factor_count(adj: Adj, parts=(3, 3, 3), blocks=None) -> int:
    """Exact number of H-factors (set partitions into blocks), DP over masks."""
    n = len(adj)
    if n % sum(parts):
        return 0
    if blocks is None:
        blocks = valid_blocks(adj, parts)
    by_v = _blocks_by_first_vertex(blocks)

    @lru_cache(maxsize=None)
    def dp(mask: int) -> int:
        if mask == 0:
            return 1
        v = (mask & -mask).bit_length() - 1
        return sum(dp(mask ^ b) for b in by_v[v] if b & mask == b)

    return dp((1 << n) - 1)


def max_packing(adj: Adj, parts=(3, 3, 3), blocks=None) -> int:
    """Maximum number of pairwise disjoint blocks (not necessarily covering)."""
    n = len(adj)
    if blocks is None:
        blocks = valid_blocks(adj, parts)
    by_v = _blocks_by_first_vertex(blocks)

    @lru_cache(maxsize=None)
    def dp(mask: int) -> int:
        if mask == 0:
            return 0
        v = (mask & -mask).bit_length() - 1
        best = dp(mask & ~(1 << v))  # leave v uncovered
        for b in by_v[v]:
            if b & mask == b:
                cand = 1 + dp(mask ^ b)
                if cand > best:
                    best = cand
        return best

    return dp((1 << n) - 1)


def copy_count_per_vertex(adj: Adj, parts=(3, 3, 3), blocks=None) -> tuple[int, ...]:
    if blocks is None:
        blocks = valid_blocks(adj, parts)
    counts = [0] * len(adj)
    for b in blocks:
        m = b
        while m:
            v = (m & -m).bit_length() - 1
            counts[v] += 1
            m &= m - 1
    return tuple(counts)


def internal_edges(adj: Adj, mask: int) -> int:
    total = 0
    m = mask
    while m:
        v = (m & -m).bit_length() - 1
        total += (adj[v] & mask).bit_count()
        m &= m - 1
    return total // 2


def greedy_factor(adj: Adj, parts=(3, 3, 3), strategy: str = "lex",
                  rng: random.Random | None = None, blocks=None) -> bool:
    """Greedy exact-cover: repeatedly take a block through the lowest
    uncovered vertex, chosen by ``strategy`` in
    {lex, max-edges, min-edges, random}.  Returns True iff it covers all."""
    n = len(adj)
    if blocks is None:
        blocks = valid_blocks(adj, parts)
    by_v = _blocks_by_first_vertex(blocks)
    # blocks through each vertex (not only as first vertex)
    through: dict[int, list[int]] = defaultdict(list)
    for b in blocks:
        m = b
        while m:
            v = (m & -m).bit_length() - 1
            through[v].append(b)
            m &= m - 1
    uncovered = (1 << n) - 1
    while uncovered:
        v = (uncovered & -uncovered).bit_length() - 1
        cands = [b for b in through[v] if b & uncovered == b]
        if not cands:
            return False
        if strategy == "lex":
            chosen = min(cands)
        elif strategy == "max-edges":
            chosen = max(cands, key=lambda b: (internal_edges(adj, b), -b))
        elif strategy == "min-edges":
            chosen = min(cands, key=lambda b: (internal_edges(adj, b), b))
        elif strategy == "random":
            if rng is None:
                raise ValueError("random strategy needs rng")
            chosen = rng.choice(cands)
        else:
            raise ValueError(f"unknown strategy {strategy!r}")
        uncovered ^= chosen
    return True


def find_factor(adj: Adj, parts=(3, 3, 3), blocks=None):
    """One H-factor as a list of block masks, or None (backtracking search).

    Much faster than counting when blocks are abundant; counting is
    reserved for graphs where the exact number of factors is the point.
    """
    n = len(adj)
    if n % sum(parts):
        return None
    if blocks is None:
        blocks = valid_blocks(adj, parts)
    # Try blocks with most internal edges first: dense graphs resolve fast.
    ordered = (sorted(blocks, key=lambda b: -internal_edges(adj, b))
               if len(blocks) <= 5000 else blocks)
    through: dict[int, list[int]] = defaultdict(list)
    for b in ordered:
        m = b
        while m:
            v = (m & -m).bit_length() - 1
            through[v].append(b)
            m &= m - 1

    chosen: list[int] = []

    def search(uncovered: int) -> bool:
        if uncovered == 0:
            return True
        v = (uncovered & -uncovered).bit_length() - 1
        for b in through[v]:
            if b & uncovered == b:
                chosen.append(b)
                if search(uncovered ^ b):
                    return True
                chosen.pop()
        return False

    return list(chosen) if search((1 << n) - 1) else None
