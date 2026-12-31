"""Tests on small constructed inputs. No private files are read."""
import unittest

from demo import local_cut
from peer_reversals import comparisons
from reproduce import cover, fit, make_graph, nerve, np, select


class MapperTests(unittest.TestCase):
    def test_rank_groups_and_extension(self):
        x = np.arange(7, dtype=float)
        lens = np.column_stack((x, x))
        base = cover(lens, 3, 0, "frequency")
        self.assertEqual([len(c) for c in base], [3, 0, 0, 0, 2, 0, 0, 0, 2])
        extended = cover(lens, 3, 0.25, "frequency")
        self.assertTrue(all(set(a) <= set(b) for a, b in zip(base, extended)))
        self.assertIn(3, extended[0])

    def test_merge_and_tie_break(self):
        self.assertEqual(select([(0.1, 4, []), (0.1, 2, [])])[1], 2)
        def one(ids, seed, method):
            return [(0, 1, [frozenset(ids)])]
        nodes, counts = fit([(1, 2), (1, 2), (), (1,)], one, 42, "local")
        self.assertEqual(counts, [1, 1, 0, 1])
        self.assertEqual(len(nodes), 2)

    def test_open_and_filled_triangles(self):
        nodes = {1: {1, 2}, 2: {2, 3}, 3: {1, 3}}
        filled = {k: members | {4} for k, members in nodes.items()}
        for sets, b1 in ((nodes, 1), (filled, 0)):
            self.assertEqual(make_graph(sets).number_of_edges(), 3)
            self.assertEqual(nerve(sets, full=True)[1][:2], [1, b1])

    def test_one_flip_and_duplicate_intersections(self):
        common = frozenset([1, 2, 3, 4, 5])
        nodes = {1: common | {6}, 2: common | {7}, 3: common}
        y = {1: 10, 2: 8, 3: 8, 4: 8, 5: 8, 6: 7, 7: 25}
        rows = [row for row in comparisons(nodes, y) if row["city_id"] == 1]
        self.assertEqual(local_cut(rows, nodes), (2, 1, 4))


if __name__ == "__main__":
    unittest.main()
