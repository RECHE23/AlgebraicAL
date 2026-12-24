"""BigFloat and Ball from Python: conversions both ways, comparisons and hashing consistent with int, float and
Fraction, the operators and the functions against the float values Python knows (math.pi, math.e, ...) and the
decimal module's correctly rounded exp, ln and sqrt, the roundings ordered, the special values and errors; balls
holding exact values through arithmetic and the functions, and indeterminate where they must be."""
import decimal
import math
import unittest
from decimal import Decimal
from fractions import Fraction

from algebraical import real
from algebraical.real import Ball, BigFloat

FUNCTIONS = ("sqrt", "exp", "log", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "asinh",
             "acosh", "atanh", "gamma", "lgamma", "digamma", "erf", "erfc")


def decimal_digits(value, digits):
    """A Decimal's significand rounded to `digits` digits, as BigFloat.to_string writes it."""
    sign, figures, exponent = value.quantize(Decimal(1).scaleb(value.adjusted() - digits + 1)).as_tuple()
    text = "".join(map(str, figures)).rstrip("0") or "0"
    head = text[0] + ("." + text[1:] if len(text) > 1 else "")
    return f"{'-' if sign else ''}{head}e{value.adjusted()}"


class TestBigFloat(unittest.TestCase):
    def test_construction(self):
        self.assertEqual((BigFloat(7).precision, BigFloat(2 ** 60 + 1).precision), (53, 61))
        self.assertEqual(BigFloat(0.1).as_integer_ratio(), (0.1).as_integer_ratio())
        self.assertEqual(BigFloat(Fraction(3, 8)).precision, 53)
        self.assertEqual(BigFloat(Fraction(1, 3)).precision, 53)
        self.assertEqual(float(BigFloat(Fraction(1, 3))), 1 / 3)
        self.assertEqual(float(BigFloat("0.1")), 0.1)
        self.assertEqual(float(BigFloat(Decimal("2.5"))), 2.5)
        self.assertTrue(BigFloat(Decimal("NaN")).is_nan() and BigFloat(Decimal("-0")).is_negative())
        self.assertTrue(BigFloat(float("nan")).is_nan() and BigFloat(float("-inf")).is_infinite())
        self.assertTrue(BigFloat(-0.0).is_zero() and BigFloat(-0.0).is_negative() and not BigFloat(-0.0))
        self.assertTrue(BigFloat("inf").is_infinite() and not BigFloat("inf").is_finite())
        self.assertEqual(BigFloat(BigFloat(1023), 4), 1024)
        self.assertEqual(BigFloat(BigFloat(1023), 4, "toward_zero"), 960)
        self.assertEqual(BigFloat(True), 1)
        with self.assertRaises(TypeError):
            BigFloat([1])
        with self.assertRaises(ValueError):
            BigFloat(1, 0)
        with self.assertRaises(ValueError):
            BigFloat(1, 8, "upward")

    def test_conversions(self):
        x = BigFloat(Fraction(-7, 4))
        self.assertEqual(x.as_integer_ratio(), (-7, 4))
        self.assertEqual((int(x), float(x), str(x)), (-1, -1.75, "-1.75e0"))
        self.assertEqual(repr(BigFloat(3)), "BigFloat('3e0', precision=53)")
        self.assertEqual(real.pi(100).to_string(10, "toward_zero"), "3.141592653e0")
        with self.assertRaises(ValueError):
            BigFloat("nan").as_integer_ratio()
        with self.assertRaises(OverflowError):
            BigFloat("-inf").as_integer_ratio()

    def test_comparisons_and_hashing(self):
        third = BigFloat(Fraction(1, 3))
        self.assertTrue(third < Fraction(1, 3) or third > Fraction(1, 3))
        self.assertTrue(BigFloat(0.5) == 0.5 == Fraction(1, 2) and BigFloat(2) > 1 and BigFloat(2) >= 2)
        self.assertTrue(BigFloat(1) <= 1.0 and not BigFloat(1) < 1)
        self.assertEqual({hash(BigFloat(3)), hash(BigFloat(0.5)), hash(BigFloat("-inf"))},
                         {hash(3), hash(0.5), hash(-math.inf)})
        self.assertNotEqual(hash(BigFloat("inf")), hash(BigFloat("-inf")))
        nan = BigFloat("nan")
        self.assertFalse(nan == nan or nan < 1 or nan >= 1 or nan == Fraction(1, 3))
        self.assertIsInstance(hash(nan), int)
        self.assertTrue(BigFloat("inf") > Fraction(1, 3) and BigFloat("-inf") < Fraction(1, 3))
        self.assertFalse(BigFloat(1) == "1")
        with self.assertRaises(TypeError):
            _ = BigFloat(1) < "1"  # type: ignore[operator]

    def test_operators(self):
        a, b = BigFloat(1, 100), BigFloat(3, 10)
        self.assertEqual((a / b).precision, 100)
        self.assertEqual((a / 3).to_string(20), "3.3333333333333333333e-1")
        self.assertEqual(1 / BigFloat(4), Fraction(1, 4))
        self.assertEqual((BigFloat(2) + 1, 1 + BigFloat(2), BigFloat(2) - 0.5, 5 - BigFloat(2)),
                         (3, 3, 1.5, 3))
        self.assertEqual((BigFloat(3) * Fraction(1, 2), Fraction(1, 2) * BigFloat(3)), (1.5, 1.5))
        self.assertEqual(BigFloat(1, 8) + Fraction(1, 3), BigFloat(Fraction(4, 3), 8))
        self.assertEqual((-BigFloat(2), abs(BigFloat(-2)), +BigFloat(2)), (-2, 2, 2))
        with self.assertRaises(TypeError):
            _ = BigFloat(1) + "1"  # type: ignore[operator]

    def test_functions_against_python(self):
        self.assertEqual((real.pi(), real.log_two()), (math.pi, math.log(2)))
        self.assertEqual((real.exp(1), real.log(2), real.sqrt(2)), (math.e, math.log(2), math.sqrt(2)))
        self.assertEqual(real.atan(1) * 4, math.pi)
        self.assertEqual(real.exp(BigFloat(1, 10)).precision, 10)
        self.assertEqual(real.exp(1, 53, "toward_negative"), math.e)
        self.assertEqual(real.exp(1, 53, "toward_positive"), math.nextafter(math.e, 3))
        with decimal.localcontext() as context:
            context.prec = 60
            for function, method, argument in (("exp", "exp", 3), ("log", "ln", 10), ("sqrt", "sqrt", 5)):
                expected = decimal_digits(getattr(Decimal(argument), method)(), 40)
                self.assertEqual(getattr(real, function)(argument, 200).to_string(40), expected)

    def test_functions_identities(self):
        x = BigFloat(Fraction(7, 10), 120)
        unit = real.sin(x) * real.sin(x) + real.cos(x) * real.cos(x)
        self.assertEqual(real.rounded(unit, 100), 1)
        self.assertEqual(real.rounded(real.tan(x, 200), 100),
                         real.rounded(real.div(real.sin(x, 300), real.cos(x, 300), 300), 100))
        self.assertEqual(real.rounded(real.asin(real.sin(x, 200), 200), 100), real.rounded(x, 100))
        self.assertEqual(real.rounded(real.acos(real.cos(x, 200), 200), 100), real.rounded(x, 100))
        for direct, inverse in (("sinh", "asinh"), ("cosh", "acosh"), ("tanh", "atanh")):
            value = getattr(real, inverse)(getattr(real, direct)(x, 200), 200)
            self.assertEqual(real.rounded(value, 100), real.rounded(x, 100))
        self.assertEqual(real.add(1, 2), 3)
        self.assertEqual((real.sub(1, Fraction(1, 3), 8), real.mul(3, 5), real.div(1, 8)),
                         (real.sub(1, BigFloat(Fraction(1, 3), 8), 8), 15, 0.125))
        self.assertTrue(real.log(-1).is_nan() and real.asin(2).is_nan() and real.log(0) == BigFloat("-inf"))
        with self.assertRaises(OverflowError):
            real.exp(BigFloat(2 ** 62))
        # The special functions against math's (a double's error is below 4 units of its last place here).
        for name, function in (("gamma", math.gamma), ("lgamma", math.lgamma), ("erf", math.erf),
                               ("erfc", math.erfc)):
            for argument in (0.5, 1.75, -2.25, 3.0, 7.5):
                self.assertTrue(math.isclose(float(getattr(real, name)(argument)), function(argument), rel_tol=1e-15),
                                (name, argument))
        self.assertEqual(real.gamma(BigFloat(Fraction(1, 2)), 200), real.sqrt(real.pi(300), 200))
        self.assertEqual((real.gamma(21), real.erf(0), real.erfc(-30, 24)), (math.factorial(20), 0, 2))
        self.assertTrue(real.gamma(-3).is_nan() and real.gamma(BigFloat("-0")) == BigFloat("-inf"))
        with self.assertRaises(OverflowError):
            real.erfc(BigFloat(2 ** 31))
        # ln |Γ| has no range to leave; ψ(1) = −γ, ψ(x + 1) = ψ(x) + 1/x.
        self.assertTrue(real.lgamma(BigFloat(2 ** 62)) > 2 ** 67 and real.lgamma(2) == 0 and real.lgamma(-3).is_infinite())
        self.assertTrue(math.isclose(float(real.digamma(1)), -0.5772156649015329, rel_tol=1e-15))
        self.assertTrue(math.isclose(float(real.sub(real.digamma(Fraction(7, 2), 80), real.digamma(Fraction(5, 2), 80))),
                                     0.4, rel_tol=1e-15))
        self.assertTrue(real.digamma(-2).is_nan() and real.digamma(BigFloat("-0")) == BigFloat("inf"))
        # Past 4096 bits the computation runs without the GIL, its operands read before.
        self.assertEqual(real.rounded(real.add(BigFloat(1), BigFloat(Fraction(1, 3), 5000), 5000), 10),
                         BigFloat(Fraction(4, 3), 10))
        self.assertTrue(real.exp(Ball(1, precision=5000)).contains(real.exp(1, 5100)))
        self.assertTrue((Ball(1, precision=5000) / Ball(3, precision=5000)).contains(Fraction(1, 3)))


    def test_operand_checks(self):
        # The extension checks what it is handed: the wrappers never pass these, a direct call may.
        from algebraical import _algebraical

        one = BigFloat(1)._value
        with self.assertRaises(ValueError):
            _algebraical.real_op("add", 53, 0, one, None)
        with self.assertRaises(ValueError):
            _algebraical.real_op("exp", 53, 0, None, None)
        with self.assertRaises(ValueError):
            _algebraical.real_op("exp", 53, 0, (7, False, 1, 0, 53), None)
        with self.assertRaises(ValueError):
            _algebraical.real_op("exp", 53, 0, (0, False, -1, 0, 53), None)
        with self.assertRaises(ValueError):
            _algebraical.ball_op("mul", 53, (one, one), None)

    def test_slow_paths(self):
        # Without the GIL: a far argument, a long text, a special function, a high precision; the same values.
        far = real.sin(BigFloat("1e100000"), 53)
        self.assertTrue(far.is_finite() and abs(far) <= 1)
        self.assertEqual(BigFloat("1." + "0" * 1500, 53), BigFloat(1))
        self.assertEqual(real.gamma(BigFloat(5), 2000), BigFloat(24))
        self.assertEqual(BigFloat(Fraction(1, 3), 2000).to_string(5), BigFloat(Fraction(1, 3), 53).to_string(5))

    def test_audit_regressions(self):
        # A Decimal compares exactly, as a Fraction does: equal only when equal, hashes agreeing.
        self.assertNotEqual(BigFloat("0.1", 53), Decimal("0.1"))
        self.assertEqual(BigFloat("0.5"), Decimal("0.5"))
        self.assertEqual(hash(BigFloat("0.5")), hash(Decimal("0.5")))
        self.assertTrue(BigFloat("0.1", 100) > Decimal("0.1") or BigFloat("0.1", 100) < Decimal("0.1"))
        self.assertEqual(BigFloat("0.1", 100) < Decimal("0.1"), BigFloat("0.1", 100) < Fraction(1, 10))
        self.assertFalse(Ball(BigFloat("0.1", 53)).contains(Decimal("0.1")))
        self.assertEqual(BigFloat(1, 200) + Decimal("0.1"), BigFloat(1, 200) + Fraction(1, 10))
        self.assertEqual(real.add(Decimal("0.1"), 0, 200), real.add(Fraction(1, 10), 0, 200))
        # rounded() rounds a fraction once, in the mode asked.
        self.assertLess(real.rounded(Fraction(1, 3), 8, "toward_negative"),
                        real.rounded(Fraction(1, 3), 8, "toward_positive"))
        self.assertEqual(real.rounded(Fraction(1, 3), 8, "toward_negative"), BigFloat(Fraction(85, 256)))
        # int and hash without forming 2^(10^9).
        self.assertEqual(int(BigFloat("1e-1000000000")), 0)
        self.assertEqual(int(BigFloat("-2.75")), -2)
        self.assertEqual(int(BigFloat(2 ** 70 + 2 ** 20, 80)), 2 ** 70 + 2 ** 20)
        self.assertEqual(hash(BigFloat("-2.75")), hash(Fraction(-11, 4)))
        self.assertEqual(hash(BigFloat(-1)), hash(-1))
        self.assertEqual(hash(BigFloat(2 ** 100)), hash(2 ** 100))
        self.assertIsInstance(hash(BigFloat("1e-1000000000")), int)
        with self.assertRaises(OverflowError):
            int(BigFloat("inf"))
        with self.assertRaises(ValueError):
            int(BigFloat("nan"))
        # Decimal text is read at the precision asked, as a Fraction is, not at 53 bits first.
        self.assertEqual(real.exp("0.1", 200), real.exp(Fraction(1, 10), 200))
        self.assertEqual(real.exp("0.1", 200).to_string(30), "1.10517091807564762481170782649e0")
        self.assertEqual(real.add("0.1", "0.2", 200), real.add(Fraction(1, 10), Fraction(1, 5), 200))
        self.assertTrue(real.sqrt("nan", 100).is_nan())
        self.assertEqual(real.exp("-inf", 100), BigFloat(0))
        self.assertEqual(real.add("inf", "1", 80), BigFloat("inf"))
        # The precision is checked on every path.
        for make in (lambda: BigFloat(0.0, precision=0), lambda: BigFloat(Decimal(0), precision=0),
                     lambda: Ball.indeterminate(0), lambda: Ball(BigFloat(1), precision=0),
                     lambda: real.exp(Ball(1), 53, "bogus")):  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                make()


class TestBall(unittest.TestCase):
    def test_construction(self):
        third = Ball(Fraction(1, 3), precision=64)
        self.assertTrue(third.contains(Fraction(1, 3)) and not third.is_exact() and third.precision == 64)
        self.assertTrue(Ball(3).is_exact() and Ball(BigFloat(3)).is_exact() and Ball(Ball(3)).is_exact())
        wide = Ball(1, radius=0.5)
        self.assertTrue(wide.contains(1.5) and wide.contains(Fraction(1, 2)) and not wide.contains(1.6))
        self.assertEqual((wide.lower(), wide.upper()), (0.5, 1.5))
        self.assertTrue(Ball(1, radius=Fraction(1, 3)).contains(Fraction(4, 3)))
        with self.assertRaises(ValueError):
            Ball(1, radius=-1)
        self.assertFalse(Ball(BigFloat("inf")).is_finite())
        self.assertFalse(Ball(1, radius=math.inf).is_finite())
        self.assertFalse(Ball(math.inf).is_finite() or Ball(Decimal("NaN")).is_finite())
        self.assertEqual((wide.lower(8), wide.upper(8)), (0.5, 1.5))
        with self.assertRaises(ValueError):
            wide.lower(0)
        self.assertTrue(Ball.indeterminate().contains(5) and Ball.indeterminate().contains(Fraction(1, 3)))
        self.assertTrue(Ball.pi(100).contains(real.pi(300)) and Ball.log_two().contains(real.log_two(300)))
        self.assertEqual(str(Ball(10, radius=2)), "1e1 +/- 2e0")
        self.assertEqual(repr(Ball(10, radius=2)), "Ball('1e1', '2e0', precision=53)")
        self.assertEqual(str(Ball.indeterminate()), "nan +/- inf")

    def test_arithmetic(self):
        third = Ball(Fraction(1, 3), precision=64)
        self.assertTrue((third + third + third).contains(1) and (third * 3).contains(1) and (3 * third).contains(1))
        self.assertTrue((1 - third).contains(Fraction(2, 3)) and (third - 1).contains(Fraction(-2, 3)))
        self.assertTrue((1 / third).contains(3) and (third / 2).contains(Fraction(1, 6)))
        self.assertTrue((Ball(3) * Ball(3)).is_exact() and (-Ball(3)).contains(-3) and (+third) is third)
        self.assertTrue((third + Ball(1, precision=200)).precision == 200)
        self.assertFalse((Ball(1) / Ball(0, radius=1)).is_finite())
        self.assertTrue(Ball(0, radius=2).overlaps(Ball(3, radius=1)) and not Ball(0, radius=1).overlaps(Ball(3)))
        self.assertTrue(Ball(0, radius=2).contains(Ball(1, radius=1)))
        self.assertFalse(Ball(0, radius=1).contains(Ball(1, radius=1)))
        with self.assertRaises(TypeError):
            _ = Ball(1) + "1"  # type: ignore[operator]

    def test_functions(self):
        x = Ball(Fraction(1, 2), radius=Fraction(1, 2 ** 20), precision=80)
        for name in FUNCTIONS:
            enclosure = getattr(real, name)(x)
            self.assertIsInstance(enclosure, Ball)
            if name == "acosh":
                self.assertFalse(enclosure.is_finite())
                continue
            for end in (Fraction(1, 2) - Fraction(1, 2 ** 20), Fraction(1, 2) + Fraction(1, 2 ** 20)):
                self.assertTrue(enclosure.contains(getattr(real, name)(BigFloat(end), 300)), name)
        self.assertEqual(real.exp(Ball(1, precision=100), 60).precision, 60)
        self.assertTrue(real.exp(Ball(1, precision=100)).contains(real.exp(1, 300)))
        self.assertFalse(real.log(Ball(0, radius=1)).is_finite())
        # repr reads back, the indeterminate ball included (its midpoint "nan", its radius "inf").
        for ball in (Ball.indeterminate(80), Ball(Fraction(1, 3), radius=Fraction(1, 2 ** 40)), Ball(1)):
            again = eval(repr(ball), {"Ball": Ball})
            self.assertEqual((again.is_finite(), again.precision), (ball.is_finite(), ball.precision))
            self.assertTrue(again.contains(ball) if ball.is_finite() else not again.is_finite())
        self.assertTrue(Ball("1e100000").contains(Fraction(10) ** 100000))
        self.assertFalse(real.gamma(Ball(-2, radius=Fraction(1, 2 ** 10))).is_finite())
        self.assertTrue(real.gamma(Ball(Fraction(3, 2), radius=Fraction(1, 4))).contains(Fraction(8856, 10000)))
        self.assertTrue(real.lgamma(Ball(Fraction(3, 2), radius=Fraction(1, 4))).contains(Fraction(-1214, 10000)))
        self.assertFalse(real.digamma(Ball(-2, radius=Fraction(1, 2 ** 10))).is_finite())
        self.assertTrue(real.digamma(Ball(1, radius=Fraction(1, 2 ** 10))).contains(Fraction(-5772, 10000)))


if __name__ == "__main__":
    unittest.main()
