"""Exact census tables for tripartitefactor-lab.  Run: python3 -m benchmarks.bench"""

import random
from collections import Counter

from tripartitefactorlab.core import (
    alpha_number,
    circulant,
    complete,
    complete_multipartite,
    copy_count_per_vertex,
    delete_random_edges,
    delta,
    factor_count,
    find_factor,
    greedy_factor,
    has_copy,
    join_split,
    max_packing,
    random_graph,
    threshold,
    two_cliques,
    two_cliques_cross,
    valid_blocks,
)


def table1_thresholds():
    print("== 1. Asymptotic threshold 1/2 + (r-2)/(2h) by parts ==")
    for parts in [(3, 3, 3), (3, 3, 4), (3, 4, 5), (4, 4, 4), (3, 3, 10), (5, 5, 5)]:
        thr = threshold(parts)
        print(f"  {parts} h={sum(parts)} threshold={thr} ~ {float(thr):.4f}")


def table2_two_cliques():
    print("== 2. Two cliques n=18 (alpha=2): factor only at balance ==")
    for a in range(5, 14):
        g = two_cliques(18, a)
        blocks = valid_blocks(g)
        print(f"  a={a} b={18-a} delta={delta(g)} blocks={len(blocks)} "
              f"factors={factor_count(g, blocks=blocks)}")


def table3_join():
    print("== 3. Join S + (R1+R2) n=18 (alpha=2): factor already at delta=8 ==")
    for s in range(0, 16):
        r = 18 - s
        g = join_split(s, r // 2, r - r // 2)
        blocks = valid_blocks(g)
        count = factor_count(g, blocks=blocks) if s <= 11 else None
        print(f"  S={s} R=({r//2},{r-r//2}) delta={delta(g)} blocks={len(blocks)} "
              f"factors={count if count is not None else '>=1 (existence)'}")


def table4_multipartite():
    print("== 4. Complete multipartite n=18: many blocks, packing 1, no factor ==")
    for sizes in [(6, 6, 6), (5, 6, 7), (4, 7, 7), (4, 4, 10), (3, 6, 9), (9, 9), (2, 8, 8)]:
        g = complete_multipartite(sizes)
        blocks = valid_blocks(g)
        mincopy = min(copy_count_per_vertex(g, blocks=blocks)) if blocks else 0
        print(f"  {sizes} delta={delta(g)} alpha={alpha_number(g)} blocks={len(blocks)} "
              f"min-copies/vertex={mincopy} packing={max_packing(g, blocks=blocks)} "
              f"factors={factor_count(g, blocks=blocks)}")


def table5_circulant():
    print("== 5. Circulant C_n(1..d): finite obstruction above 5n/9 ==")
    for d in range(4, 9):
        g = circulant(18, d)
        blocks = valid_blocks(g)
        print(f"  n=18 d={d} delta={delta(g)} alpha={alpha_number(g)} "
              f"blocks={len(blocks)} factors={factor_count(g, blocks=blocks)}")
    for n, d in [(27, 6), (27, 7), (27, 9), (36, 9)]:
        g = circulant(n, d)
        print(f"  n={n} d={d} delta={delta(g)} ({delta(g)}/{n}) copy={has_copy(g)}")


def table6_cross():
    print("== 6. Two cliques + random cross edges q (alpha=2), n=18, 20 trials ==")
    for a in [6, 7, 8, 9, 10, 11, 12]:
        rng = random.Random(7)
        stats = []
        for _ in range(20):
            g = two_cliques_cross(18, a, 0.3, rng)
            stats.append((delta(g), find_factor(g) is not None))
        print(f"  q=0.3 a={a} factor={sum(s[1] for s in stats)}/20 "
              f"delta {min(s[0] for s in stats)}..{max(s[0] for s in stats)}")
    for q in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7]:
        rng = random.Random(11)
        stats = []
        for _ in range(20):
            g = two_cliques_cross(18, 8, q, rng)
            stats.append((delta(g), find_factor(g) is not None))
        print(f"  a=8 q={q} factor={sum(s[1] for s in stats)}/20 "
              f"delta {min(s[0] for s in stats)}..{max(s[0] for s in stats)}")


def table7_random():
    print("== 7. Random G(18,p), 20 trials each (seed 42) ==")
    for p in [0.4, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8]:
        rng = random.Random(42)
        stats = []
        for _ in range(20):
            g = random_graph(18, p, rng)
            blocks = valid_blocks(g)
            stats.append((delta(g), alpha_number(g), find_factor(g, blocks=blocks) is not None,
                          len(blocks)))
        nofac = [s[0] for s in stats if not s[2]]
        print(f"  p={p} factor={sum(s[2] for s in stats)}/20 "
              f"alpha={dict(sorted(Counter(s[1] for s in stats).items()))} "
              f"blocks-avg={sum(s[3] for s in stats)/20:.1f} "
              f"max-delta-no-factor={max(nofac) if nofac else None}")


def table8_deletion():
    print("== 8. K18 minus k random edges, 20 trials each (seed 3) ==")
    for k in [9, 18, 27, 36, 45, 54, 72]:
        rng = random.Random(3)
        stats = []
        for _ in range(20):
            g = delete_random_edges(18, k, rng)
            blocks = valid_blocks(g)
            stats.append((delta(g), alpha_number(g), find_factor(g, blocks=blocks) is not None,
                          len(blocks)))
        print(f"  del={k} factor={sum(s[2] for s in stats)}/20 "
              f"delta {min(s[0] for s in stats)}..{max(s[0] for s in stats)} "
              f"alpha={dict(sorted(Counter(s[1] for s in stats).items()))} "
              f"blocks-avg={sum(s[3] for s in stats)/20:.0f}")


def table9_greedy():
    print("== 9. Greedy vs oracle (only graphs where a factor exists) ==")

    def trial(name, gen, trials):
        oracle = 0
        res = Counter()
        for i in range(trials):
            g = gen()
            blocks = valid_blocks(g)
            if find_factor(g, blocks=blocks) is not None:
                oracle += 1
                for strat in ["lex", "max-edges", "min-edges"]:
                    if greedy_factor(g, strategy=strat, blocks=blocks):
                        res[strat] += 1
                if greedy_factor(g, strategy="random", rng=random.Random(1000 + i),
                                 blocks=blocks):
                    res["random1"] += 1
                for k in range(20):
                    if greedy_factor(g, strategy="random",
                                     rng=random.Random(5000 + 100 * i + k), blocks=blocks):
                        res["random20"] += 1
                        break
        print(f"  {name}: oracle {oracle}/{trials} greedy "
              f"lex={res['lex']} max-edges={res['max-edges']} "
              f"min-edges={res['min-edges']} random1={res['random1']} "
              f"random20={res['random20']}")

    rng = random.Random(42)
    trial("G(18,0.8)", lambda: random_graph(18, 0.8, rng), 20)
    rng = random.Random(3)
    trial("K18-36 edges", lambda: delete_random_edges(18, 36, rng), 20)
    rng = random.Random(7)
    trial("two-clique-cross a=8 q=0.3", lambda: two_cliques_cross(18, 8, 0.3, rng), 20)
    trial("join S=6,R=(6,6)", lambda: join_split(6, 6, 6), 1)
    trial("multipartite (6,6,6)", lambda: complete_multipartite((6, 6, 6)), 1)


def table10_variants():
    print("== 10. Other parts: (3,3,4) n=20 census, (3,4,5)/(4,4,4) circulant copy ==")
    parts = (3, 3, 4)
    for name, g in [("two-cliques 10+10", two_cliques(20, 10)),
                    ("two-cliques 9+11", two_cliques(20, 9)),
                    ("multipartite (6,6,8)", complete_multipartite((6, 6, 8))),
                    ("circulant d=6", circulant(20, 6)),
                    ("complete", complete(20))]:
        blocks = valid_blocks(g, parts)
        count = factor_count(g, parts, blocks) if len(blocks) <= 5000 else None
        print(f"  (3,3,4) {name} delta={delta(g)} alpha={alpha_number(g)} "
              f"blocks={len(blocks)} "
              f"factors={count if count is not None else '>=1 (existence)'}")
    for parts in [(3, 4, 5), (4, 4, 4)]:
        g = circulant(24, 8)
        print(f"  {parts} circulant n=24 d=8 delta={delta(g)} alpha={alpha_number(g)} "
              f"copy={has_copy(g, parts)}")


if __name__ == "__main__":
    table1_thresholds()
    table2_two_cliques()
    table3_join()
    table4_multipartite()
    table5_circulant()
    table6_cross()
    table7_random()
    table8_deletion()
    table9_greedy()
    table10_variants()
