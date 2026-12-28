"""RealAlgebraic and ComplexAlgebraic from Python: the roots of polynomials over Z and Q, exact arithmetic and comparisons (results rational
and irrational, mixed with int and Fraction), integer and rational powers and real roots, the hash consistent with Fraction's, the conversions to Ball, float and
text, and the errors."""
import math
import threading
import time
from decimal import Decimal
import unittest
from fractions import Fraction

from algebraical import real
from algebraical.algebraic import ComplexAlgebraic, RealAlgebraic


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



class TestComplexAlgebraic(unittest.TestCase):
    def test_roots_and_parts(self):
        cube = ComplexAlgebraic.roots([-2, 0, 0, 1])
        self.assertEqual(len(cube), 3)
        self.assertEqual(cube[2], RealAlgebraic.roots([-2, 0, 0, 1])[0])
        self.assertEqual(sum(cube, ComplexAlgebraic()), 0)
        self.assertEqual(cube[0].conjugate(), cube[1])
        self.assertEqual(cube[0].real.minimal_polynomial, [1, 0, 0, 4])
        self.assertAlmostEqual(complex(cube[1]), 2 ** (1 / 3) * complex(-0.5, 3 ** 0.5 / 2))
        self.assertTrue(cube[2].is_real() and not cube[0].is_real() and not cube[0].is_rational())
        self.assertEqual(cube[1].minimal_polynomial, [-2, 0, 0, 1])
        self.assertEqual((cube[1].index, cube[1].degree), (1, 3))
        self.assertEqual(ComplexAlgebraic.from_index([2, 0, 0, -1], 1), cube[1])
        self.assertEqual(ComplexAlgebraic.roots([Fraction(-1, 2), 1]), [ComplexAlgebraic(Fraction(1, 2))])
        with self.assertRaises(ValueError):
            ComplexAlgebraic.from_index([1, 0, 1], 2)
        with self.assertRaises(ValueError):
            ComplexAlgebraic.roots([0])

    def test_arithmetic(self):
        i = ComplexAlgebraic.i()
        self.assertEqual(i * i, -1)
        self.assertEqual((1 + i) ** 8, 16)
        self.assertEqual(i ** -1, -i)
        self.assertEqual(1 / i, i.conjugate())
        self.assertEqual(i.reciprocal(), -i)
        self.assertEqual(+i, i)
        self.assertEqual(2 - i, -(i - 2))
        self.assertEqual(ComplexAlgebraic(1 + 2j), 1 + 2 * i)
        self.assertEqual(ComplexAlgebraic(RealAlgebraic(3)), 3)
        root2 = RealAlgebraic.roots([-2, 0, 1])[1]
        z = root2 + i
        self.assertEqual(z.minimal_polynomial, [9, 0, -2, 0, 1])
        self.assertEqual(z - root2, i)
        self.assertEqual((z * z.conjugate()).real, 3)
        self.assertEqual(z.imag, 1)
        self.assertEqual(Fraction(1, 2) * (z + z.conjugate()), root2)
        self.assertEqual(str(ComplexAlgebraic(Fraction(1, 2)) - 3 * i), "1/2 - 3i")
        self.assertEqual(ComplexAlgebraic(Fraction(5, 2)), 2.5)
        self.assertNotEqual(i, 2.5)
        self.assertIn("root 1 of [1, 0, 1]", repr(i))
        imaginary = i.to_ball(100)[1]
        self.assertTrue(imaginary.lower() <= 1 <= imaginary.upper())
        self.assertEqual(hash(ComplexAlgebraic(3)), hash(3))
        self.assertEqual(hash(i), hash(ComplexAlgebraic.roots([1, 0, 1])[1]))
        self.assertFalse(ComplexAlgebraic(0))
        self.assertTrue(i)
        with self.assertRaises(ZeroDivisionError):
            i / 0
        with self.assertRaises(ZeroDivisionError):
            ComplexAlgebraic(0) ** -1
        with self.assertRaises(TypeError):
            i + [1]  # type: ignore[operator]
        with self.assertRaises(TypeError):
            i ** 0.5  # type: ignore[operator]
        self.assertEqual(i.__eq__([1]), NotImplemented)

    def test_text_from_balls(self):
        # Text, complex() and is_real() from balls, a rational part recognised exactly, not from the parts' resultants
        # (seconds at degree 8 before): 2^(1/20)·i, and roots of degree 20 with no rational part, each quickly.
        z = ComplexAlgebraic.roots([-2] + [0] * 19 + [1])[10]
        start = time.perf_counter()
        self.assertEqual(str(z), "0 + 1.0352649238413775e0i")
        self.assertEqual(complex(z), 1.0352649238413776j)
        self.assertFalse(z.is_real())
        w = ComplexAlgebraic.roots([3, -1, 0, 2] + [0] * 16 + [1])[10]
        self.assertEqual(str(w), "-1.318663628924266e-1 - 1.0793441210095765e0i")
        self.assertEqual(complex(w), complex(-0.1318663628924266, -1.0793441210095764))
        self.assertIn("≈ -1.318663629e-1 - 1.079344121e0i", repr(w))
        self.assertLess(time.perf_counter() - start, 5.0)
        # Up to degree 4, as the parts give them.
        for coefficients in ([1, 0, 1], [-2, 0, 0, 1], [9, 0, -2, 0, 1], [5, -4, 1], [1, 1, 1, 1, 1], [-1, 2, -3, 0, 1]):
            for x in ComplexAlgebraic.roots(coefficients):
                re, im = x.real, x.imag
                self.assertEqual(x.is_real(), not im)
                self.assertEqual(complex(x), complex(float(re), float(im)))
                if im:
                    sign, size = (" - ", -im) if im < 0 else (" + ", im)
                    self.assertEqual(x.to_string(10), re.to_string(10) + sign + size.to_string(10) + "i")
                else:
                    self.assertEqual(x.to_string(10), re.to_string(10))

    def test_gil_released(self):
        # A root of degree 40, its roots isolated again to write it: another thread advances meanwhile.
        z = ComplexAlgebraic.roots([-2] + [0] * 39 + [1])[3]
        ticks = [0]
        done = threading.Event()

        def count():
            while not done.is_set():
                ticks[0] += 1
                time.sleep(0.01)

        counter = threading.Thread(target=count)
        counter.start()
        try:
            seen = ticks[0]
            self.assertTrue(str(z).startswith("-9.676806913722464e-1 - "))
            self.assertGreater(ticks[0], seen)
        finally:
            done.set()
            counter.join()

    def test_equal_numbers_hash_alike(self):
        # For each pair among int, Fraction, float, Decimal, complex, RealAlgebraic and ComplexAlgebraic: == implies
        # equal hashes, so that a set or a dict keeps one of them.
        root2 = RealAlgebraic.roots([-2, 0, 1])[1]
        groups = [
            [3, Fraction(3), 3.0, Decimal(3), complex(3, 0), real.BigFloat(3), RealAlgebraic(3), ComplexAlgebraic(3)],
            [Fraction(-5, 2), -2.5, Decimal("-2.5"), complex(-2.5, 0), real.BigFloat(-2.5), RealAlgebraic(Fraction(-5, 2)),
             ComplexAlgebraic(Fraction(-5, 2))],
            [root2, ComplexAlgebraic.roots([-2, 0, 1])[1], ComplexAlgebraic(root2)],
            [complex(1, 2), ComplexAlgebraic(1 + 2j), ComplexAlgebraic(1) + 2 * ComplexAlgebraic.i()],
            [complex(-0.5, -0.25), ComplexAlgebraic(complex(-0.5, -0.25))],
            [1j, ComplexAlgebraic.i(), ComplexAlgebraic.roots([1, 0, 1])[1]],
        ]
        for group in groups:
            complex_algebraic = next(x for x in group if isinstance(x, ComplexAlgebraic))
            for a in group:
                self.assertEqual(complex_algebraic, a, a)  # ComplexAlgebraic equals each (RealAlgebraic takes no complex)
                for b in group:
                    if a == b:
                        self.assertEqual(hash(a), hash(b), (a, b))
        self.assertEqual(len({root2, ComplexAlgebraic.roots([-2, 0, 1])[1]}), 1)
        self.assertEqual(len({ComplexAlgebraic(1 + 2j), 1 + 2j}), 1)
        # A number of Q(i) whose parts no float holds, and one of degree 2 not in Q(i): hashed all the same.
        third = ComplexAlgebraic(Fraction(1, 3)) + ComplexAlgebraic.i()
        self.assertEqual(hash(third), hash(ComplexAlgebraic(Fraction(1, 3)) + ComplexAlgebraic.i()))
        cube_root_unity = ComplexAlgebraic.roots([1, 1, 1])[0]
        self.assertEqual(hash(cube_root_unity), hash((1, 1, 1)))

    def test_equality_with_what_is_not_a_number(self):
        # NaN and the infinities, as a float, a Decimal, a BigFloat or a complex part, equal no algebraic number (they
        # raised ValueError or OverflowError); a BigFloat compares exactly, so == stays transitive through
        # RealAlgebraic; an irrational number equals no float.
        one, i = ComplexAlgebraic(1), ComplexAlgebraic.i()
        for other in (math.nan, math.inf, -math.inf, Decimal("NaN"), Decimal("Infinity"), Decimal("-Infinity"),
                      complex(math.nan, 0), complex(math.inf, 0), complex(1, math.inf), real.BigFloat(math.inf),
                      real.BigFloat(math.nan)):
            self.assertFalse(one == other, other)
            self.assertTrue(one != other, other)
            self.assertFalse(i == other, other)
        half = real.BigFloat(0.5)
        self.assertTrue(half == RealAlgebraic(0.5) == ComplexAlgebraic(0.5) == half)
        self.assertNotEqual(ComplexAlgebraic(Fraction(1, 3)), real.BigFloat(1 / 3))
        self.assertNotEqual(ComplexAlgebraic(RealAlgebraic.roots([-2, 0, 1])[1]), 2 ** 0.5)

    def test_from_index_refuses_a_reducible_polynomial(self):
        # x² − 1 once gave a "number" of degree 2 that printed as -1 but was unequal to -1.
        for polynomial in ([-1, 0, 1], [0, 0, 1], [1, 2, 1], [2, 0, 0, 0, -1, 0, 1]):
            with self.assertRaises(ValueError):
                ComplexAlgebraic.from_index(polynomial, 0)
        self.assertEqual(ComplexAlgebraic.from_index([-4, 0, 2], 1), ComplexAlgebraic.roots([-2, 0, 1])[1])
        with self.assertRaises(ValueError):
            ComplexAlgebraic.from_index([5], 0)


if __name__ == "__main__":
    unittest.main()
