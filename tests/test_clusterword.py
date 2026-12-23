import unittest
from itertools import product

from clusterword.core import (
    SELECTORS, block_order, bwt, bwt_inverse, census, clustering_splits,
    duval_factorization, factorization_depth, is_clustering,
    is_clustering_lyndon, is_lyndon, is_lyndon_suffix,
    is_perfectly_clustering, is_primitive,
    is_product_of_two_palindromes, mobius_phi_count, parikh,
    product_converse, rotations, runs, selector_success,
    standard_factorization,
)


def all_words(sigma, n):
    return ["".join(p) for p in product("abcd"[:sigma], repeat=n)]


class TestBwt(unittest.TestCase):
    def test_bwt_examples(self):
        self.assertEqual(bwt("abc"), "cab")
        self.assertEqual(bwt("abbc"), "cabb")
        self.assertEqual(bwt("aab"), "baa")

    def test_bwt_is_permutation_and_conjugation_invariant(self):
        for w in all_words(3, 5):
            self.assertEqual(sorted(bwt(w)), sorted(w))
            for r in rotations(w):
                self.assertEqual(bwt(r), bwt(w))

    def test_bwt_inverse_lyndon(self):
        for sigma, n in ((2, 8), (3, 7), (4, 6)):
            for w in all_words(sigma, n):
                if is_lyndon(w):
                    self.assertEqual(bwt_inverse(bwt(w)), w)

    def test_bwt_inverse_primitive_is_rotation(self):
        for w in all_words(3, 6):
            if is_primitive(w):
                self.assertIn(bwt_inverse(bwt(w)), rotations(w))


class TestLyndon(unittest.TestCase):
    def test_lyndon_two_definitions_agree(self):
        for sigma, n in ((3, 7), (4, 6)):
            for w in all_words(sigma, n):
                self.assertEqual(is_lyndon(w), is_lyndon_suffix(w), w)

    def test_primitive(self):
        self.assertFalse(is_primitive("abcabc"))
        self.assertTrue(is_primitive("abcab"))
        self.assertFalse(is_lyndon("aa"))

    def test_duval_factorization(self):
        for w in all_words(3, 7):
            factors = duval_factorization(w)
            self.assertEqual("".join(factors), w)
            self.assertTrue(all(is_lyndon(f) for f in factors))
            self.assertTrue(all(factors[i] >= factors[i + 1]
                                for i in range(len(factors) - 1)))


class TestClustering(unittest.TestCase):
    def test_examples(self):
        self.assertTrue(is_clustering_lyndon("abc"))       # bw = cab
        self.assertFalse(is_perfectly_clustering("abc"))
        self.assertTrue(is_perfectly_clustering("abb"))    # bw = bba
        self.assertFalse(is_clustering("aabb"))            # bw = baba
        self.assertEqual(block_order("abc"), "cab")
        self.assertEqual(runs("cabb"), 3)

    def test_binary_clustering_equals_perfect_and_phi(self):
        for n in range(2, 13):
            c = census(2, n)
            self.assertEqual(c["clustering_lyndon"], c["perfect_lyndon"])
            self.assertEqual(len(c["clustering_lyndon"]),
                             mobius_phi_count(n))

    def test_census_counts_ternary(self):
        expected = {3: (8, 8, 6), 5: (48, 26, 14), 7: (312, 54, 24),
                    10: (5880, 68, 36)}
        for n, (ly, cl, pf) in expected.items():
            c = census(3, n)
            self.assertEqual(
                (len(c["lyndon"]), len(c["clustering_lyndon"]),
                 len(c["perfect_lyndon"])), (ly, cl, pf))

    def test_census_counts_quaternary(self):
        c = census(4, 8)
        self.assertEqual((len(c["lyndon"]), len(c["clustering_lyndon"]),
                          len(c["perfect_lyndon"])), (8160, 392, 92))

    def test_ternary_pi_orders_only_three(self):
        orders = set()
        for n in range(3, 11):
            for w in census(3, n)["clustering_lyndon"]:
                if len(set(w)) == 3:
                    orders.add(block_order(w))
        self.assertEqual(orders, {"bca", "cab", "cba"})

    def test_quaternary_pi_orders_thirteen(self):
        orders = set()
        for n in range(4, 9):
            for w in census(4, n)["clustering_lyndon"]:
                if len(set(w)) == 4:
                    orders.add(block_order(w))
        self.assertEqual(len(orders), 13)
        self.assertTrue(all(not o.startswith("a") for o in orders))
        self.assertIn("dcba", orders)

    def test_palindrome_product_equals_perfect(self):
        for sigma, max_n in ((3, 9), (4, 8)):
            for n in range(2, max_n + 1):
                words = census(sigma, n)["clustering_lyndon"]
                pal = {w for w in words
                       if is_product_of_two_palindromes(w)}
                perf = {w for w in words if is_perfectly_clustering(w)}
                self.assertEqual(pal, perf)


class TestFactorization(unittest.TestCase):
    def test_standard_factorization_always_clustering(self):
        for sigma, max_n in ((2, 10), (3, 10), (4, 8)):
            for n in range(2, max_n + 1):
                for w in census(sigma, n)["clustering_lyndon"]:
                    u, v = standard_factorization(w)
                    self.assertEqual(u + v, w)
                    self.assertTrue(is_clustering_lyndon(u), (w, u, v))
                    self.assertTrue(is_clustering_lyndon(v), (w, u, v))
                    self.assertLess(u, v)

    def test_other_selectors_fail(self):
        words = [w for n in range(2, 11)
                 for w in census(3, n)["clustering_lyndon"]]
        self.assertEqual(
            selector_success(words, "longest_lyndon_suffix"), len(words))
        for name in SELECTORS:
            if name != "longest_lyndon_suffix":
                self.assertLess(selector_success(words, name), len(words))

    def test_split_not_unique_in_general(self):
        # abc splits as a|bc and ab|c, both clustering Lyndon.
        self.assertEqual(clustering_splits("abc"), [1, 2])
        self.assertEqual(standard_factorization("abc"), ("a", "bc"))
        # Binary (Christoffel) words: the split is unique in census range.
        for n in range(2, 11):
            for w in census(2, n)["clustering_lyndon"]:
                self.assertEqual(len(clustering_splits(w)), 1)

    def test_extreme_split_multiplicity(self):
        self.assertEqual(clustering_splits("abbbbbbbbc"),
                         list(range(1, 10)))

    def test_depth(self):
        self.assertEqual(factorization_depth("a"), 0)
        self.assertEqual(factorization_depth("abc"), 2)

    def test_product_converse(self):
        pool = [w for n in range(1, 7)
                for w in census(3, n)["clustering_lyndon"]]
        stats, examples = product_converse(pool)
        # u >= v never gives a Lyndon product; u < v always does, but
        # clustering is rare.
        self.assertEqual(stats[(True, True, True)], 336)
        self.assertEqual(stats[(True, True, False)], 2365)
        self.assertEqual(examples[(True, True, False)],
                         ("a", "abb", "aabb", "baba"))

    def test_parikh_ternary(self):
        for n in range(3, 11):
            for w in census(3, n)["clustering_lyndon"]:
                if set(w) == set("abc"):
                    p = parikh(w, "abc")
                    from math import gcd
                    self.assertEqual(gcd(gcd(p[0], p[1]), p[2]), 1)


if __name__ == "__main__":
    unittest.main()
