import itertools
import random
import unittest

from pathsplit_lab.core import (
    best_bfs_parity, binary_tree, book_graph, caterpillar, ceil_half,
    circulant, complete_bipartite, complete_graph, cycle_graph,
    cycle_partition, disjoint_cliques, feasible_ab, find_cycles,
    folklore_partition, greedy_insert, grid_graph, has_cycle_order,
    hill_climb_adversarial, hypercube, ladder_graph, layer_parity_partition,
    local_search, longest_path, make_graph, optimal_partition,
    partition_value, path_graph, path_number, path_number_table,
    petersen_graph, planted_path_chords, proof_search, random_chordal,
    random_gnp, random_tree, simulated_annealing, split_graph, star_graph,
    warmup_partition, wheel_graph, windmill,
)


def q_opt(g):
    n = len(g)
    pn, _ = path_number_table(g)
    opt, cnt, mask = optimal_partition(pn, n)
    return pn, pn[(1 << n) - 1], opt, cnt, mask


class TestPathNumber(unittest.TestCase):
    def test_known_values(self):
        self.assertEqual(path_number(complete_graph(7)), 7)
        self.assertEqual(path_number(path_graph(9)), 9)
        self.assertEqual(path_number(cycle_graph(8)), 8)
        self.assertEqual(path_number(star_graph(10)), 3)
        self.assertEqual(path_number(petersen_graph()), 10)
        self.assertEqual(path_number(grid_graph(3, 4)), 12)
        self.assertEqual(path_number(hypercube(4)), 16)
        self.assertEqual(path_number(disjoint_cliques([5, 5, 5])), 5)
        self.assertEqual(path_number(make_graph(5, [])), 1)
        self.assertEqual(path_number(make_graph(1, [])), 1)

    def test_pn_table_subsets(self):
        g = complete_graph(6)
        pn, _ = path_number_table(g)
        for mask in range(64):
            self.assertEqual(pn[mask], mask.bit_count())
        g = path_graph(6)
        pn, _ = path_number_table(g)
        self.assertEqual(pn[0b101010], 1)   # ba dinh roi
        self.assertEqual(pn[0b000111], 3)
        self.assertEqual(pn[0], 0)

    def test_longest_path_valid(self):
        rng = random.Random(3)
        for _ in range(20):
            g = random_gnp(10, 0.4, rng)
            pn, dp = path_number_table(g)
            path = longest_path(g, dp)
            self.assertEqual(len(path), pn[(1 << 10) - 1])
            self.assertEqual(len(set(path)), len(path))
            for u, v in zip(path, path[1:]):
                self.assertTrue((g[u] >> v) & 1)

    def test_longest_path_fixed_order(self):
        g = path_graph(10)
        _, dp = path_number_table(g)
        self.assertEqual(len(longest_path(g, dp, order=6)), 6)


class TestOptimalPartition(unittest.TestCase):
    def test_complete_tight(self):
        for n in range(2, 11):
            _, q, opt, cnt, _ = q_opt(complete_graph(n))
            self.assertEqual(opt, ceil_half(q))

    def test_bipartite_opt_one(self):
        for g in (path_graph(10), grid_graph(3, 4), hypercube(3),
                  complete_bipartite(4, 6), binary_tree(15),
                  ladder_graph(6), random_tree(12, random.Random(1))):
            _, _, opt, _, _ = q_opt(g)
            self.assertEqual(opt, 1)

    def test_disjoint_cliques_tight(self):
        _, q, opt, _, _ = q_opt(disjoint_cliques([5, 5, 5]))
        self.assertEqual((q, opt), (5, 3))
        _, q, opt, _, _ = q_opt(disjoint_cliques([6, 6, 4]))
        self.assertEqual((q, opt), (6, 3))

    def test_petersen(self):
        _, q, opt, _, _ = q_opt(petersen_graph())
        self.assertEqual((q, opt), (10, 2))

    def test_theorem_exhaustive_n5(self):
        pairs = list(itertools.combinations(range(5), 2))
        for bits in range(1 << len(pairs)):
            g = make_graph(5, [pairs[i] for i in range(len(pairs))
                               if (bits >> i) & 1])
            pn, q, opt, _, _ = q_opt(g)
            self.assertLessEqual(opt, ceil_half(q))
            # dang manh a <= b <= a+2 va (a,b) tong quat a+b=q
            for a in range(6):
                for b in range(a, 6):
                    if a + b == q:
                        self.assertIsNotNone(feasible_ab(pn, 5, a, b))
                    if b <= a + 2 and a + b >= q:
                        self.assertIsNotNone(feasible_ab(pn, 5, a, b))

    def test_theorem_random(self):
        rng = random.Random(5)
        gens = [lambda: random_gnp(12, 0.5, rng),
                lambda: split_graph(6, 7, 0.5, rng),
                lambda: random_chordal(13, 0.3, rng),
                lambda: planted_path_chords(10, 0.1, rng, extra_leaves=4)]
        for gen in gens:
            for _ in range(15):
                _, q, opt, _, _ = q_opt(gen())
                self.assertLessEqual(opt, ceil_half(q))


class TestProofConstructions(unittest.TestCase):
    def test_layer_parity_tree(self):
        g = random_tree(12, random.Random(2))
        pn, _ = path_number_table(g)
        mask = layer_parity_partition(g, [0])
        self.assertEqual(partition_value(pn, 12, mask), 1)

    def test_find_cycles(self):
        self.assertTrue(has_cycle_order(petersen_graph(), 5))
        self.assertFalse(has_cycle_order(petersen_graph(), 7))
        self.assertTrue(has_cycle_order(complete_graph(6), 6))
        cycles = find_cycles(cycle_graph(6), 6)
        self.assertEqual(len(cycles), 1)
        self.assertEqual(find_cycles(path_graph(6), 4), [])

    def test_cycle_partition(self):
        # chu trinh 6 + la treo: b=6, dinh dinh kem <= 6
        g = make_graph(9, [(i, (i + 1) % 6) for i in range(6)]
                       + [(0, 6), (2, 7), (4, 8)])
        pn, _ = path_number_table(g)
        r = cycle_partition(g, (0, 1, 2, 3, 4, 5), 6, pn)
        self.assertIsNotNone(r)
        mask, val = r
        full = (1 << 9) - 1
        self.assertLessEqual(pn[full ^ mask], 6)   # phan B chua U

    def test_folklore(self):
        rng = random.Random(4)
        for _ in range(10):
            g = random_gnp(11, 0.4, rng)
            pn, q, _, _, _ = q_opt(g)
            for a in (1, 2):
                mask, _ = folklore_partition(g, a, rng)
                self.assertLessEqual(pn[mask], a)
                self.assertLessEqual(pn[(1 << 11) - 1 ^ mask], q - a)

    def test_proof_search_finds(self):
        rng = random.Random(6)
        gens = [lambda: random_gnp(12, 0.4, rng),
                lambda: split_graph(6, 8, 0.5, rng),
                lambda: random_chordal(13, 0.3, rng),
                lambda: planted_path_chords(10, 0.05, rng, extra_leaves=5),
                lambda: disjoint_cliques([5, 5, 4]),
                lambda: windmill(5, 4)]
        for gen in gens:
            for _ in range(8):
                g = gen()
                n = len(g)
                pn, q, _, _, _ = q_opt(g)
                a = ceil_half(q)
                mask, method = proof_search(g, a, a, rng)
                self.assertIsNotNone(mask, f"proof_search fail {method}")
                self.assertLessEqual(pn[mask], a)
                self.assertLessEqual(pn[(1 << n) - 1 ^ mask], a)

    def test_warmup_bound(self):
        rng = random.Random(8)
        for _ in range(30):
            g = random_gnp(11, rng.choice([0.2, 0.5, 0.8]), rng)
            pn, q, opt, _, _ = q_opt(g)
            _, dp = path_number_table(g)
            val = partition_value(pn, 11, warmup_partition(g, pn, dp))
            self.assertLessEqual(val, -(-2 * q // 3))


class TestHeuristics(unittest.TestCase):
    def test_heuristics_at_least_opt(self):
        rng = random.Random(9)
        for _ in range(15):
            g = random_gnp(11, 0.45, rng)
            pn, q, opt, _, _ = q_opt(g)
            for mask in (best_bfs_parity(g, pn), greedy_insert(g, pn),
                         local_search(g, pn, rng, restarts=4),
                         simulated_annealing(g, pn, rng, steps=800)):
                self.assertGreaterEqual(partition_value(pn, 11, mask), opt)

    def test_local_search_usually_optimal(self):
        rng = random.Random(10)
        hits = 0
        for _ in range(20):
            g = random_gnp(11, 0.5, rng)
            pn, q, opt, _, _ = q_opt(g)
            mask = local_search(g, pn, rng, restarts=8,
                                seeds=[greedy_insert(g, pn),
                                       best_bfs_parity(g, pn)])
            hits += partition_value(pn, 11, mask) == opt
        self.assertGreaterEqual(hits, 18)

    def test_greedy_disjoint_cliques(self):
        g = disjoint_cliques([5, 5, 5])
        pn, q, opt, _, _ = q_opt(g)
        self.assertEqual(partition_value(pn, 15, greedy_insert(g, pn)), opt)
        # BFS parity te tren hop clique roi
        self.assertGreater(
            partition_value(pn, 15, best_bfs_parity(g, pn)), opt)

    def test_hill_climb(self):
        rng = random.Random(12)
        g, best, hist = hill_climb_adversarial(
            random_gnp(10, 0.4, rng), rng, steps=120,
            objective="tightness", min_q=7)
        self.assertEqual(hist, sorted(hist))
        pn, q, opt, _, _ = q_opt(g)
        self.assertLessEqual(opt, ceil_half(q))  # dinh ly khong bi pha


class TestFamilies(unittest.TestCase):
    def test_sizes(self):
        self.assertEqual(len(windmill(8, 4)), 25)
        self.assertEqual(len(book_graph(10)), 12)
        self.assertEqual(len(caterpillar(8, 2)), 24)
        self.assertEqual(len(circulant(14, [1, 5])), 14)
        self.assertEqual(len(wheel_graph(9)), 9)
        self.assertEqual(len(split_graph(6, 8, 0.5, random.Random(0))), 14)
        self.assertEqual(len(planted_path_chords(
            10, 0.1, random.Random(0), extra_leaves=3)), 13)

    def test_random_tree_edges(self):
        g = random_tree(12, random.Random(0))
        self.assertEqual(sum(a.bit_count() for a in g) // 2, 11)


if __name__ == "__main__":
    unittest.main()
