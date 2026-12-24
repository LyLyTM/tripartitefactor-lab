import itertools
import random
import unittest
from fractions import Fraction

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
    is_valid_block,
    is_valid_block_bruteforce,
    join_split,
    max_packing,
    random_graph,
    threshold,
    two_cliques,
    two_cliques_cross,
    valid_blocks,
)


class TestThreshold(unittest.TestCase):
    def test_threshold_values(self):
        self.assertEqual(threshold((3, 3, 3)), Fraction(5, 9))
        self.assertEqual(threshold((3, 3, 4)), Fraction(11, 20))
        self.assertEqual(threshold((3, 4, 5)), Fraction(13, 24))
        self.assertEqual(threshold((4, 4, 4)), Fraction(7, 12))
        self.assertEqual(threshold((5, 5, 5)), Fraction(3, 5))

    def test_threshold_uses_smallest_part(self):
        self.assertEqual(threshold((10, 3, 3)), Fraction(17, 32))


class TestOracleCharacterisation(unittest.TestCase):
    def test_component_oracle_matches_bruteforce(self):
        rng = random.Random(0)
        for trial in range(6):
            g = random_graph(12, [0.3, 0.5, 0.7][trial % 3], rng)
            for comb in itertools.combinations(range(12), 9):
                mask = sum(1 << v for v in comb)
                self.assertEqual(
                    is_valid_block(g, mask),
                    is_valid_block_bruteforce(g, mask),
                    (trial, comb),
                )

    def test_complete_graph_every_subset_is_block(self):
        g = complete(18)
        self.assertEqual(len(valid_blocks(g)), 48620)  # C(18, 9)
        self.assertIsNotNone(find_factor(g))
        self.assertEqual(factor_count(complete(9)), 1)

    def test_has_copy_matches_blocks(self):
        for n, d in [(18, 6), (18, 7)]:
            g = circulant(n, d)
            self.assertEqual(has_copy(g), len(valid_blocks(g)) > 0)


class TestStructuredFamilies(unittest.TestCase):
    def test_two_cliques_only_balanced_has_factor(self):
        for a in range(5, 14):
            g = two_cliques(18, a)
            self.assertEqual(alpha_number(g), 2)
            self.assertEqual(factor_count(g) > 0, a == 9, a)
        self.assertEqual(factor_count(two_cliques(18, 9)), 1)
        self.assertEqual(len(valid_blocks(two_cliques(18, 8))), 10)

    def test_join_split_always_factor_alpha_two(self):
        for s in range(0, 13):
            r = 18 - s
            g = join_split(s, r // 2, r - r // 2)
            self.assertEqual(alpha_number(g), 2)
            self.assertIsNotNone(find_factor(g), s)
        self.assertEqual(delta(join_split(2, 8, 8)), 9)
        self.assertEqual(factor_count(join_split(2, 8, 8)), 2)

    def test_multipartite_abundance_without_factor(self):
        g = complete_multipartite((5, 6, 7))
        blocks = valid_blocks(g)
        self.assertEqual(len(blocks), 7000)
        self.assertEqual(min(copy_count_per_vertex(g, blocks=blocks)), 3000)
        self.assertEqual(max_packing(g, blocks=blocks), 1)
        self.assertEqual(factor_count(g, blocks=blocks), 0)
        self.assertEqual(delta(g), 11)
        self.assertEqual(alpha_number(g), 7)

    def test_multipartite_balanced_has_many_factors(self):
        g = complete_multipartite((6, 6, 6))
        self.assertEqual(factor_count(g), 4000)
        self.assertEqual(alpha_number(g), 6)

    def test_circulant_finite_obstruction(self):
        g = circulant(18, 6)
        self.assertEqual(delta(g), 12)  # 2n/3, above the 5n/9 threshold
        self.assertEqual(alpha_number(g), 2)
        self.assertEqual(valid_blocks(g), [])
        g7 = circulant(18, 7)
        self.assertEqual(factor_count(g7), 711)

    def test_circulant_larger_n_copy_appears_below_threshold(self):
        g = circulant(27, 7)
        self.assertEqual(delta(g), 14)  # 14/27 < 5/9
        self.assertEqual(alpha_number(g), 3)
        self.assertTrue(has_copy(g))


class TestRandomFamilies(unittest.TestCase):
    def test_two_cliques_cross_alpha_always_two(self):
        rng = random.Random(7)
        for _ in range(5):
            g = two_cliques_cross(18, 8, 0.3, rng)
            self.assertEqual(alpha_number(g), 2)

    def test_two_cliques_cross_balanced_always_factor(self):
        rng = random.Random(7)
        for _ in range(5):
            g = two_cliques_cross(18, 9, 0.1, rng)
            self.assertGreater(factor_count(g), 0)

    def test_delete_few_edges_keeps_factor(self):
        rng = random.Random(3)
        for _ in range(3):
            g = delete_random_edges(18, 9, rng)
            self.assertIsNotNone(find_factor(g))


class TestGreedy(unittest.TestCase):
    def test_greedy_complete_and_multipartite(self):
        self.assertTrue(greedy_factor(complete(18), strategy="lex"))
        self.assertTrue(
            greedy_factor(complete_multipartite((6, 6, 6)), strategy="lex")
        )

    def test_greedy_can_fail_where_oracle_succeeds(self):
        # join_split(6, 6, 6) has 20 factors but lex greedy gets stuck.
        g = join_split(6, 6, 6)
        self.assertGreater(factor_count(g), 0)
        self.assertFalse(greedy_factor(g, strategy="lex"))


class TestVariants(unittest.TestCase):
    def test_334_two_cliques(self):
        parts = (3, 3, 4)
        self.assertEqual(factor_count(two_cliques(20, 10), parts), 1)
        self.assertEqual(factor_count(two_cliques(20, 9), parts), 0)

    def test_334_circulant_no_copy(self):
        g = circulant(20, 6)
        self.assertEqual(delta(g), 12)
        self.assertEqual(alpha_number(g), 2)
        self.assertEqual(valid_blocks(g, (3, 3, 4)), [])


if __name__ == "__main__":
    unittest.main()
