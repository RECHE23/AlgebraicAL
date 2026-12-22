"""Rational approximation against fractions.Fraction, continued fractions by their definition, and the simplest
rational of an interval by brute force."""
import math
import random
import unittest
from decimal import Decimal
from fractions import Fraction

from algebraical import rational


def brute_simplest(low, high):
    d = 1
    while True:
        up, down = math.ceil(low * d), math.floor(high * d)
        if up <= down:
            n = up if up > 0 else (down if down < 0 else 0)
            return Fraction(n, d)
        d += 1


class TestRational(unittest.TestCase):
    def test_inputs(self):
        for x in (Fraction(355, 113), "355/113", 3.25, Decimal("3.25"), 7):
            self.assertEqual(rational.from_continued_fraction(rational.continued_fraction(x)), Fraction(x))

    def test_continued_fractions(self):
        self.assertEqual(rational.continued_fraction(Fraction(415, 93)), [4, 2, 6, 7])
        self.assertEqual(rational.continued_fraction(Fraction(-7, 3)), [-3, 1, 2])
        self.assertEqual(rational.convergents(Fraction(415, 93)),
                         [Fraction(4), Fraction(9, 2), Fraction(58, 13), Fraction(415, 93)])
        self.assertEqual(rational.from_continued_fraction(iter([1, 2, 3])), Fraction(10, 7))
        with self.assertRaises(ValueError):
            rational.from_continued_fraction([])
        with self.assertRaises(ZeroDivisionError):
            rational.from_continued_fraction([1, 0])
        with self.assertRaises(TypeError):
            rational.from_continued_fraction([1, 0.5])
        rng = random.Random(3)
        for _ in range(300):
            x = Fraction(rng.getrandbits(rng.choice((20, 200, 1000))) - 2**10, rng.getrandbits(150) + 1)
            terms = rational.continued_fraction(x)
            self.assertTrue(all(t > 0 for t in terms[1:]))
            self.assertEqual(rational.from_continued_fraction(terms), x)
            self.assertEqual(rational.convergents(x)[-1], x)

    def test_limit_denominator(self):
        rng = random.Random(4)
        for _ in range(500):
            x = Fraction(rng.getrandbits(rng.choice((10, 64, 300))) - 2**9, rng.getrandbits(rng.choice((8, 64, 300))) + 1)
            bound = rng.getrandbits(rng.choice((2, 10, 40, 100))) + 1
            self.assertEqual(rational.limit_denominator(x, bound), x.limit_denominator(bound))
        self.assertEqual(rational.limit_denominator(math.pi, 1000), Fraction(355, 113))
        with self.assertRaises(ValueError):
            rational.limit_denominator(Fraction(1, 3), 0)

    def test_simplest_between(self):
        rng = random.Random(5)
        for _ in range(300):
            a = Fraction(rng.randrange(-1000, 1001), rng.randrange(1, 60))
            b = a + Fraction(rng.randrange(0, 50), rng.randrange(1, 400))
            self.assertEqual(rational.simplest_between(a, b), brute_simplest(a, b))
        with self.assertRaises(ValueError):
            rational.simplest_between(1, 0)


if __name__ == "__main__":
    unittest.main()
