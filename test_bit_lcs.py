import itertools
import random
import unittest

from bit_lcs import alignment, indel_distance, length, verify


def reference(a, b):
    row = [0] * (len(b) + 1)
    for x in a:
        prev, row = row, [0]
        for j, y in enumerate(b):
            row.append(max(prev[j + 1], row[-1], prev[j] + (x == y)))
    return row[-1]


class TestBitLCS(unittest.TestCase):
    def compare(self, a, b):
        target = reference(a, b)
        self.assertEqual(length(a, b), target)
        self.assertEqual(indel_distance(a, b), len(a) + len(b) - 2 * target)
        pairs = alignment(iter(a), iter(b))
        self.assertEqual(len(pairs), target)
        self.assertTrue(verify(a, b, iter(pairs)))
        i = j = -1
        for u, v in pairs:
            self.assertTrue(i < u < len(a) and j < v < len(b))
            self.assertEqual(a[u], b[v])
            i, j = u, v

    def test_all_short_binary_words(self):
        words = [w for k in range(7) for w in itertools.product((0, 1), repeat=k)]
        for a in words:
            for b in words:
                self.compare(a, b)

    def test_seeded(self):
        rng = random.Random(83171)
        for _ in range(300):
            sigma = rng.choice([1, 2, 5, 17, 71])
            a = [rng.randrange(sigma) for _ in range(rng.randrange(180))]
            b = [rng.randrange(sigma) for _ in range(rng.randrange(180))]
            self.compare(a, b)

    def test_boundary_lengths(self):
        for k in [7, 8, 9, 29, 30, 31, 63, 64, 65, 127, 128, 129, 511]:
            self.compare("a" * k + "b", "b" + "a" * k)
            self.compare("ba" * k, "ca" * k)

    def test_tokens(self):
        self.compare(["🔸", (1, 2), 4, None], [None, "🔸", 4])
        self.compare("🚃乘車🚲", "乘🚃車🚲")
        self.compare("x", "y" * 20000 + "x")
        self.compare("y" * 20000 + "x", "x")
        self.compare("mississippi", "mississippi")

    def test_noncanonical_witnesses(self):
        self.assertTrue(verify("aa", "a", [(1, 0)]))
        self.assertTrue(verify("aa", "a", [(0, 0)]))
        self.assertTrue(verify("abc", "xyz", []))
        for invalid in ([], [(-1, 0)], [(0, 2)], [(0, 0)], [(False, 0), (1, 1)],
                        [(0, 0), (0, 1)], [(0, 0), (1, 0)], [(1, 1), (0, 0)],
                        [(0, 0, 0)], [None]):
            self.assertFalse(verify("aa", "aa", invalid))
        self.assertFalse(verify("a", "b", [(0, 0)]))


if __name__ == "__main__":
    unittest.main()
