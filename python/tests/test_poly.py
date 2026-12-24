"""Polynomials against references written here: products by the schoolbook, division by its identity, roots modulo
small primes by brute force, factorisations and square-free decompositions by multiplying them back, irreducibility
by brute-force search for a factor, and known values."""
import random
import unittest
from fractions import Fraction

from algebraical import poly, real


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def mul(a, b, n=None):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim([c % n for c in out] if n else out)


def add(a, b, n=None):
    size = max(len(a), len(b))
    out = [(a[k] if k < len(a) else 0) + (b[k] if k < len(b) else 0) for k in range(size)]
    return trim([c % n for c in out] if n else out)


def expand(factorisation, n=None):
    unit, factors = factorisation
    out = [unit]
    for f, m in factors:
        for _ in range(m):
            out = mul(out, f, n)
    return trim(out)


def evaluate(p, x, n):
    value = 0
    for c in reversed(p):
        value = (value * x + c) % n
    return value


class TestPoly(unittest.TestCase):
    def test_arithmetic(self):
        rng = random.Random(5)
        for _ in range(50):
            a = [rng.randrange(-10**20, 10**20) for _ in range(rng.randrange(0, 30))]
            b = [rng.randrange(-10**20, 10**20) for _ in range(rng.randrange(0, 30))]
            self.assertEqual(poly.mul(a, b), mul(trim(a), trim(b)))
            self.assertEqual(poly.mul(a, b, modulus=97), mul(trim(a), trim(b), 97))
        self.assertEqual(poly.mul([Fraction(1, 2), 1], [2]), [Fraction(1), Fraction(2)])
        q, r = poly.div_rem([1, 0, 1], [1, 1])
        self.assertEqual((q, r), ([Fraction(-1), Fraction(1)], [Fraction(2)]))
        self.assertEqual(poly.div_rem([1, 0, 1], [1, 1], modulus=7), ([6, 1], [2]))
        with self.assertRaises(ZeroDivisionError):
            poly.div_rem([1, 1], [])
        with self.assertRaises(ZeroDivisionError):
            poly.div_rem([1, 1], [0, 0], modulus=7)
        with self.assertRaises(ValueError):
            poly.div_rem([1, 0, 1], [1, 2], modulus=4)  # 2 is not a unit modulo 4

    def test_gcd_resultant(self):
        self.assertEqual(poly.gcd([-6, 11, -6, 1], [2, -3, 1]), [2, -3, 1])
        self.assertEqual(poly.gcd([Fraction(1, 2), 1], [1, 2]), [Fraction(1, 2), Fraction(1)])
        self.assertEqual(poly.gcd([], []), [])
        g, s, t = poly.gcdext([1, 0, 1], [1, 1])
        self.assertEqual(add(mul(s, [1, 0, 1]), mul(t, [1, 1])), g)
        g, s, t = poly.gcdext([1, 0, 1], [1, 1], modulus=13)
        self.assertEqual(add(mul(s, [1, 0, 1], 13), mul(t, [1, 1], 13), 13), g)
        self.assertEqual(poly.resultant([1, 0, 1], [-1, 0, 1]), 4)
        self.assertEqual(poly.resultant([1, 2, 0, 1], [3, 0, 1, 0, 0, 1]), 221)  # SymPy 1.14 gives -221
        self.assertEqual(poly.resultant([Fraction(1, 2), 1], [1, 1]), Fraction(1, 2))
        self.assertEqual(poly.discriminant([1, 1, 0, 1]), -31)
        self.assertEqual(poly.discriminant([1, 1, 0, 1], modulus=7), (-31) % 7)

    def test_factor(self):
        self.assertEqual(poly.factor([-1, 0, 0, 0, 1]), (1, [([-1, 1], 1), ([1, 1], 1), ([1, 0, 1], 1)]))
        self.assertEqual(poly.factor([1, 0, -10, 0, 1]), (1, [([1, 0, -10, 0, 1], 1)]))
        self.assertEqual(poly.factor([6, 0, -6]), (-6, [([-1, 1], 1), ([1, 1], 1)]))
        self.assertEqual(poly.factor([]), (0, []))
        self.assertEqual(poly.factor([Fraction(-1, 2), 0, Fraction(1, 2)]),
                         (Fraction(1, 2), [([Fraction(-1), Fraction(1)], 1), ([Fraction(1), Fraction(1)], 1)]))
        self.assertEqual(poly.square_free([2, 4, 2]), (2, [([1, 1], 2)]))
        rng = random.Random(7)
        for p in (2, 3, 101, 2**61 - 1):
            for _ in range(10):
                f = [rng.randrange(p) for _ in range(rng.randrange(1, 25))] + [1 + rng.randrange(p - 1)]
                g = mul(f, mul(f[:3] + [1], f[:3] + [1], p), p)
                factorisation = poly.factor(g, modulus=p)
                self.assertEqual(expand(factorisation, p), g)
                for factor, _ in factorisation[1]:
                    self.assertTrue(poly.is_irreducible(factor, p))
                self.assertEqual(expand(poly.square_free(g, modulus=p), p), g)
        for _ in range(20):
            f = [rng.randrange(-9, 10) for _ in range(rng.randrange(1, 6))] + [rng.randrange(1, 4)]
            g = mul(f, mul(f, [rng.randrange(-5, 6), 1]))
            self.assertEqual(expand(poly.factor(g)), g)
        with self.assertRaises(ValueError):
            poly.factor([1, 1], modulus=9)

    def test_real_roots(self):
        F = Fraction
        self.assertEqual(poly.real_roots([-2, 0, 1]), [(F(-4), F(0), 1), (F(0), F(4), 1)])
        self.assertEqual(poly.real_roots([0, -1, 0, 1])[1], (F(0), F(0), 1))
        self.assertEqual(poly.real_roots([1, 0, 1]), [])
        found = poly.real_roots([0, 0, F(1, 9), F(2, 3), 1])  # x^2 (x + 1/3)^2 over Q
        self.assertEqual([m for _, _, m in found], [2, 2])
        self.assertTrue(found[0][0] < F(-1, 3) < found[0][1] or found[0][0] == found[0][1] == F(-1, 3))
        balls = poly.real_roots([-2, 0, 1], 64)
        self.assertEqual([m for _, m in balls], [1, 1])
        self.assertTrue(balls[1][0].contains(real.sqrt(2, 200)) and balls[0][0].contains(-real.sqrt(2, 200)))
        self.assertEqual(balls[1][0].precision, 64)
        mignotte = [-2, 200, -5000] + [0] * 4 + [1]  # x^7 − 2(50x − 1)^2: two roots a hair apart
        close = poly.real_roots(mignotte, 10)
        self.assertTrue(len(close) == 3 and not close[0][0].overlaps(close[1][0]) and close[0][0].precision > 10)
        with self.assertRaises(ValueError):
            poly.real_roots([])
        with self.assertRaises(ValueError):
            poly.real_roots([1, 1], 0)

    def test_complex_roots(self):
        found = poly.complex_roots([-2, 0, 0, 1], 64)  # x^3 − 2
        self.assertEqual([m for _, _, m in found], [1, 1, 1])
        cube = found[2][0] * found[2][0] * found[2][0]
        self.assertTrue(cube.contains(2) and found[2][1].midpoint == 0 and found[2][1].radius == 0)
        self.assertTrue(found[0][1].midpoint < 0 < found[1][1].midpoint and found[0][0].overlaps(found[1][0]))
        self.assertEqual(found[0][0].precision, 64)
        repeated = poly.complex_roots([0, 1, 0, 2, 0, 1], 53)  # x (x^2 + 1)^2
        self.assertEqual([m for _, _, m in repeated], [2, 1, 2])
        halves = poly.complex_roots([Fraction(1, 4), 0, 1], 53)  # ±i/2
        self.assertTrue(halves[1][1].contains(real.BigFloat(Fraction(1, 2))))
        self.assertEqual(poly.complex_roots([3], 53), [])
        with self.assertRaises(ValueError):
            poly.complex_roots([], 53)
        with self.assertRaises(ValueError):
            poly.complex_roots([1, 0, 1], 0)

    def test_roots_irreducible(self):
        self.assertEqual(poly.roots([-2, 3, 1, 2]), [(Fraction(1, 2), 1)])
        self.assertEqual(poly.roots([-4, 8, -5, 1], modulus=5), [(1, 1), (2, 2)])
        self.assertEqual(poly.roots([Fraction(-1, 4), 0, 1]), [(Fraction(-1, 2), 1), (Fraction(1, 2), 1)])
        rng = random.Random(9)
        for p in (2, 3, 5, 7, 31):
            for _ in range(10):
                f = trim([rng.randrange(p) for _ in range(rng.randrange(2, 9))])
                if not f:
                    continue
                found = poly.roots(f, modulus=p)
                self.assertEqual([r for r, _ in found], [x for x in range(p) if evaluate(f, x, p) == 0])
        # Irreducibility modulo 2 by brute force over every polynomial of smaller degree.
        for bits in range(2, 64):
            f = [(bits >> k) & 1 for k in range(bits.bit_length())]
            reducible = any(poly.div_rem(f, [(d >> k) & 1 for k in range(d.bit_length())], modulus=2)[1] == []
                            for d in range(2, bits) if 0 < d.bit_length() - 1 < len(f) - 1)
            self.assertEqual(poly.is_irreducible(f, 2), not reducible, f)
        with self.assertRaises(ValueError):
            poly.roots([])
        with self.assertRaises(ValueError):
            poly.is_irreducible([1, 1], 6)

    def test_errors(self):
        with self.assertRaises(TypeError):
            poly.mul([1, 1], [1], modulus=Fraction(1, 2))  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            poly.mul([1, 1], [1], modulus=0)
        with self.assertRaises(TypeError):
            poly.mul([1.5, 1], [1], modulus=7)  # type: ignore[list-item]


if __name__ == "__main__":
    unittest.main()
