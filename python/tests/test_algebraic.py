"""RealAlgebraic from Python: the roots of polynomials over Z and Q, exact arithmetic and comparisons (results rational
and irrational, mixed with int and Fraction), integer and rational powers and real roots, the hash consistent with Fraction's, the conversions to Ball, float and
text, and the errors."""
import math
from decimal import Decimal
import unittest
from fractions import Fraction

from algebraical import real
from algebraical.algebraic import RealAlgebraic


class TestRealAlgebraic(unittest.TestCase):
    def setUp(self):
        self.two = RealAlgebraic.roots([-2, 0, 1])[1]
        self.three = RealAlgebraic.roots([-3, 0, 1])[1]

    def test_roots(self):
        roots = RealAlgebraic.roots([0, 0, -2, 0, 1])  # x^2 (x^2 − 2)
        self.assertEqual([r.degree for r in roots], [2, 1, 2])
        self.assertTrue(roots[0] < roots[1] < roots[2] and roots[1] == 0 and not roots[1])
        self.assertEqual(RealAlgebraic.roots([Fraction(-1, 4), 0, 1]), [Fraction(-1, 2), Fraction(1, 2)])
        self.assertEqual(RealAlgebraic.roots([1, 0, 1]), [])
        low, high = self.two.interval
        self.assertTrue(low < Fraction(14142, 10000) < high and high - low <= 8)
        self.assertEqual(self.two.minimal_polynomial, [-2, 0, 1])
        with self.assertRaises(ValueError):
            RealAlgebraic.roots([])

    def test_arithmetic(self):
        two, three = self.two, self.three
        self.assertEqual((two + three).minimal_polynomial, [1, 0, -10, 0, 1])
        self.assertEqual((two + three) * (three - two), 1)
        self.assertEqual((two * two).as_fraction(), Fraction(2))
        self.assertEqual(two * three, RealAlgebraic.roots([-6, 0, 1])[1])
        self.assertEqual(two / two, 1)
        self.assertEqual(1 / two, two / 2)
        self.assertEqual(two.reciprocal() * 2, two)
        self.assertEqual((two + Fraction(1, 2)).minimal_polynomial, [-7, -4, 4])
        self.assertEqual(Fraction(1, 2) + two, two + Fraction(1, 2))
        self.assertEqual(3 - two, -(two - 3))
        self.assertEqual(-two * 3, -(two + two + two))
        self.assertTrue(abs(-two) == two and +two is two and abs(two) == two)
        self.assertEqual(RealAlgebraic(Fraction(1, 3)) * 3, 1)
        self.assertEqual(RealAlgebraic("2/4"), Fraction(1, 2))
        self.assertEqual(RealAlgebraic(RealAlgebraic(5)), 5)
        with self.assertRaises(ZeroDivisionError):
            two / 0
        with self.assertRaises(ZeroDivisionError):
            RealAlgebraic(0).reciprocal()
        with self.assertRaises(TypeError):
            two + [1]  # type: ignore[operator]

    def test_powers_and_roots(self):
        two = self.two
        self.assertEqual(two ** 2, 2)
        self.assertEqual((two ** 3).minimal_polynomial, [-8, 0, 1])
        self.assertEqual(two ** -2, Fraction(1, 2))
        self.assertEqual(((two + 1) ** 5).minimal_polynomial, [-1, -82, 1])
        self.assertEqual(RealAlgebraic(2) ** Fraction(1, 2), two)
        self.assertEqual(RealAlgebraic(8) ** Fraction(-2, 3), Fraction(1, 4))
        cube = RealAlgebraic(-2) ** Fraction(1, 3)
        self.assertEqual(cube.minimal_polynomial, [2, 0, 0, 1])
        self.assertAlmostEqual(float(cube), -(2 ** (1 / 3)))
        self.assertEqual(two.root(3).minimal_polynomial, [-2, 0, 0, 0, 0, 0, 1])
        self.assertEqual((3 + 2 * two).root(2), two + 1)
        self.assertEqual(RealAlgebraic(0).root(2), 0)
        with self.assertRaises(ValueError):
            (-two).root(2)
        with self.assertRaises(ValueError):
            two.root(0)
        with self.assertRaises(TypeError):
            two.root(2.0)  # type: ignore[arg-type]
        with self.assertRaises(ZeroDivisionError):
            RealAlgebraic(0) ** -1
        with self.assertRaises(TypeError):
            two ** 0.5  # type: ignore[operator]
        with self.assertRaises(OverflowError):
            two ** (2 ** 70)

    def test_comparisons_and_hashing(self):
        two, three = self.two, self.three
        self.assertTrue(two < three and three > two and two <= two and two >= two and two != three)
        self.assertTrue(Fraction(141, 100) < two < Fraction(142, 100) and 1 < two and two > 1)
        self.assertEqual(hash(two * two), hash(2))
        self.assertEqual(hash(two), hash(RealAlgebraic.roots([-2, 0, 1])[1]))
        self.assertEqual(len({two, RealAlgebraic.roots([-2, 0, 1])[1], two * two, 2}), 2)
        self.assertFalse(two == "x")
        with self.assertRaises(TypeError):
            _ = two < [1]  # type: ignore[operator]
        # A float, a BigFloat and a Decimal compare exactly, their infinities and NaN without raising.
        one = RealAlgebraic(1)
        self.assertTrue(one == 1.0 and one == real.BigFloat(1) and one == Decimal("1.0") and one != 1.5)
        self.assertTrue(two < 1.5 and two > 1.4 and two < real.BigFloat(Fraction(3, 2)) and two > Decimal("1.41"))
        for nan in (math.nan, Decimal("NaN"), real.BigFloat("nan")):
            self.assertFalse(one == nan or one < nan or one > nan or one <= nan or one >= nan)  # type: ignore[operator]
            self.assertTrue(one != nan)
        for inf in (math.inf, Decimal("Infinity"), real.BigFloat("inf")):
            self.assertTrue(one < inf and one > -inf and one != inf)  # type: ignore[operator]
        with self.assertRaises(ValueError):
            two.to_string(0)

    def test_conversions(self):
        two = self.two
        self.assertEqual(float(two), math.sqrt(2))
        self.assertEqual(str(two), "1.414213562373095e0")
        self.assertEqual(two.to_string(30), "1.41421356237309504880168872421e0")
        self.assertEqual(str(RealAlgebraic(Fraction(-7, 3))), "-7/3")
        self.assertEqual(repr(RealAlgebraic(Fraction(-7, 3))), "RealAlgebraic(Fraction(-7, 3))")
        self.assertTrue(repr(two).startswith("RealAlgebraic(root of [-2, 0, 1] in ("))
        self.assertTrue(two.to_ball(200).contains(real.sqrt(2, 400)))
        with self.assertRaises(ValueError):
            two.as_fraction()


if __name__ == "__main__":
    unittest.main()
