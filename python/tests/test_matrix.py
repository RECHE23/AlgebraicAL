"""Matrices against references written here: products by the schoolbook, determinants by cofactor expansion, kernels,
inverses and solutions by their products, ranks by the kernel's dimension, and the errors."""
import random
import unittest
from fractions import Fraction

from algebraical import matrix


def mul(a, b, n=None):
    out = [[sum(a[i][t] * b[t][j] for t in range(len(b))) for j in range(len(b[0]) if b else 0)] for i in range(len(a))]
    return [[c % n for c in row] for row in out] if n else out


def cofactor(a):
    if not a:
        return 1
    return sum((-1) ** c * a[0][c] * cofactor([row[:c] + row[c + 1:] for row in a[1:]]) for c in range(len(a)))


def random_matrix(rng, rows, columns, rank):
    left = [[rng.randint(-3, 3) for _ in range(rank)] for _ in range(rows)]
    right = [[rng.randint(-9, 9) for _ in range(columns)] for _ in range(rank)]
    return mul(left, right) if rank else [[0] * columns for _ in range(rows)]


class MatrixTest(unittest.TestCase):
    def test_products_and_determinants(self):
        rng = random.Random(5)
        for _ in range(100):
            n = rng.randint(0, 5)
            a = random_matrix(rng, n, n, rng.randint(0, n))
            b = random_matrix(rng, n, 3, 2)
            self.assertEqual(matrix.mul(a, b), mul(a, b))
            self.assertEqual(matrix.mul(a, b, modulus=7), mul(a, b, 7))
            d = matrix.det(a)
            self.assertIsInstance(d, int)
            self.assertEqual(d, cofactor(a))
            self.assertEqual(matrix.det(a, modulus=101), cofactor(a) % 101)
            self.assertEqual(matrix.det([[Fraction(c, 2) for c in row] for row in a]), Fraction(cofactor(a), 2**n))
            self.assertEqual(matrix.rank(a) == n, d != 0)
        self.assertEqual(matrix.det([]), 1)
        self.assertEqual(matrix.mul([[1, 2]], [[3], [4]]), [[11]])
        # From order 16 the multimodular method: the same as the rational determinant, exact Gaussian elimination.
        for n, bits in ((16, 8), (20, 64), (24, 200)):
            a = [[rng.getrandbits(bits) - 2 ** (bits - 1) for _ in range(n)] for _ in range(n)]
            self.assertEqual(Fraction(matrix.det(a)), matrix.det([[Fraction(c) for c in row] for row in a]))

    def test_elimination(self):
        rng = random.Random(6)
        for _ in range(100):
            rows, columns = rng.randint(1, 5), rng.randint(1, 5)  # no row reads as 0 × 0
            a = random_matrix(rng, rows, columns, rng.randint(0, min(rows, columns)))
            form, pivots = matrix.rref(a)
            r = matrix.rank(a)
            self.assertEqual(len(pivots), r)
            self.assertEqual(matrix.rank(a, modulus=10007), len(matrix.rref(a, modulus=10007)[1]))
            for i, c in enumerate(pivots):
                self.assertEqual([form[t][c] for t in range(rows)], [int(t == i) for t in range(rows)])
            basis = matrix.kernel(a)
            self.assertEqual(len(basis), columns - r)
            for v in basis:
                self.assertTrue(all(isinstance(c, Fraction) for c in v))
                self.assertEqual(mul(a, [[c] for c in v]), [[0]] * rows)
            for v in matrix.kernel(a, modulus=13):
                self.assertEqual(mul(a, [[c] for c in v], 13), [[0]] * rows)

    def test_inverse_and_solve(self):
        # Modulo 6 the first entry is a zero divisor; the unit below it is the pivot.
        self.assertEqual(matrix.inverse([[2, 1], [1, 1]], modulus=6), [[1, 5], [5, 2]])
        self.assertEqual(matrix.det([[2]], modulus=6), 2)
        rng = random.Random(7)
        solved = 0
        for _ in range(100):
            n = rng.randint(1, 5)
            a = random_matrix(rng, n, n, n)
            if cofactor(a) == 0:
                with self.assertRaises(ValueError):
                    matrix.inverse(a)
                continue
            solved += 1
            identity = [[int(i == j) for j in range(n)] for i in range(n)]
            self.assertEqual(mul(matrix.inverse(a), a), identity)
            b = [rng.randint(-5, 5) for _ in range(n)]
            x = matrix.solve(a, b)
            self.assertEqual([sum(a[i][j] * x[j] for j in range(n)) for i in range(n)], b)
            bm = [[rng.randint(-5, 5) for _ in range(2)] for _ in range(n)]
            self.assertEqual(mul(a, matrix.solve(a, bm)), bm)
            if cofactor(a) % 101:
                self.assertEqual(mul(matrix.inverse(a, modulus=101), a, 101), identity)
        self.assertGreater(solved, 50)
        self.assertEqual(matrix.inverse([[2, 1], [1, 3]]), [[Fraction(3, 5), Fraction(-1, 5)], [Fraction(-1, 5), Fraction(2, 5)]])

    def test_charpoly(self):
        rng = random.Random(9)
        for _ in range(50):
            n = rng.randint(0, 5)
            a = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
            p = matrix.charpoly(a)
            self.assertEqual(len(p), n + 1)
            self.assertEqual(p[-1], 1)
            self.assertEqual(p[0], (-1) ** n * cofactor(a))
            self.assertEqual(matrix.charpoly(a, modulus=12), [c % 12 for c in p])
            self.assertEqual(matrix.charpoly([[Fraction(c) for c in row] for row in a]), p)
        self.assertEqual(matrix.charpoly([[1, 2], [3, 4]]), [-2, -5, 1])
        with self.assertRaises(ValueError):
            matrix.charpoly([[1, 2, 3], [4, 5, 6]])

    def test_errors(self):
        with self.assertRaises(ValueError):
            matrix.det([[1, 2], [3]])
        with self.assertRaises(ValueError):
            matrix.det([[1, 2, 3], [4, 5, 6]])
        with self.assertRaises(ValueError):
            matrix.mul([[1, 2]], [[1, 2]])
        with self.assertRaises(ValueError):
            matrix.inverse([[2, 1], [4, 1]], modulus=6)  # no unit in the first column
        with self.assertRaises(ValueError):
            matrix.solve([[1, 1], [1, 1]], [1, 2])
        with self.assertRaises(ValueError):
            matrix.solve([[1, 0], [0, 1]], [1, 2, 3])
        with self.assertRaises(ValueError):
            matrix.det([[1]], modulus=0)


class LatticeTest(unittest.TestCase):
    def test_hermite_smith(self):
        rng = random.Random(8)
        for _ in range(60):
            rows, columns = rng.randint(1, 5), rng.randint(1, 5)
            a = random_matrix(rng, rows, columns, rng.randint(0, min(rows, columns)))
            h, u = matrix.hermite_with_transform(a)
            self.assertEqual(h, matrix.hermite(a))
            self.assertEqual(mul(u, a), h)
            self.assertIn(cofactor(u), (1, -1))
            s = matrix.smith(a)
            diagonal = [s[k][k] for k in range(min(rows, columns))]
            self.assertEqual(sum(1 for x in diagonal if x), matrix.rank(a))
            for x, y in zip(diagonal, diagonal[1:]):
                self.assertTrue(x == 0 and y == 0 or x and y % x == 0)
        self.assertEqual(matrix.smith([[2, 0], [0, 3]]), [[1, 0], [0, 6]])

    def test_lll(self):
        knapsack = [[1, 0, 0, 1345], [0, 1, 0, 35], [0, 0, 1, 154]]
        self.assertEqual(matrix.lll(knapsack), [[0, 9, -2, 7], [1, 1, -9, -6], [1, -3, -8, 8]])
        b, u = matrix.lll_with_transform(knapsack, delta="99/100")
        self.assertEqual(mul(u, knapsack), b)
        self.assertEqual(b, matrix.lll(knapsack, Fraction(99, 100)))
        with self.assertRaises(ValueError):
            matrix.lll([[1, 2], [2, 4]])
        with self.assertRaises(ValueError):
            matrix.lll(knapsack, delta=Fraction(1, 4))
        with self.assertRaises(TypeError):
            matrix.hermite([[Fraction(1, 2)]])

    def test_lll_floating(self):
        rng = random.Random(7)
        n = 12
        knapsack = [[int(i == j) for j in range(n)] + [rng.getrandbits(300)] for i in range(n)]
        b, u = matrix.lll_floating_with_transform(knapsack, delta="99/100")
        self.assertEqual(mul(u, knapsack), b)
        self.assertEqual(b, matrix.lll_floating(knapsack, Fraction(99, 100)))
        self.assertEqual(matrix.hermite(b), matrix.hermite(knapsack))
        # Size-reduced and Lovász's condition, on fractions.
        star, norms = [], []
        for i, row in enumerate(b):
            w = [Fraction(x) for x in row]
            mu = Fraction(0)
            for j in range(i):
                mu = sum(x * y for x, y in zip(row, star[j])) / norms[j]
                self.assertLessEqual(abs(mu), Fraction(1, 2))
                w = [x - mu * y for x, y in zip(w, star[j])]
            norm = sum(x * x for x in w)
            if i:
                self.assertGreaterEqual(norm, (Fraction(99, 100) - mu * mu) * norms[-1])
            star.append(w)
            norms.append(norm)
        with self.assertRaises(ValueError):
            matrix.lll_floating([[1, 2], [2, 4]])
        with self.assertRaises(ValueError):
            matrix.lll_floating(knapsack, delta=1)


if __name__ == "__main__":
    unittest.main()
