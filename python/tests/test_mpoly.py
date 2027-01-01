"""algebraical.mpoly: sparse multivariate polynomials as dicts, over the integers, the rationals and the residues."""
import random
import sys
import time
import unittest
from fractions import Fraction

from algebraical import mpoly


def _naive_mul(a, b, modulus=None):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    if modulus is not None:
        out = {e: c % modulus for e, c in out.items()}
    return {e: c for e, c in out.items() if c != 0}


class TestMpoly(unittest.TestCase):
    def test_products(self):
        x_plus_y = {(1, 0): 1, (0, 1): 1}
        self.assertEqual(mpoly.mul(x_plus_y, x_plus_y), {(2, 0): 1, (1, 1): 2, (0, 2): 1})
        self.assertEqual(mpoly.mul({(1, 0): 1, (0, 1): -1}, x_plus_y), {(2, 0): 1, (0, 2): -1})
        self.assertEqual(mpoly.mul({}, x_plus_y), {})
        rng = random.Random(5)
        for _ in range(30):
            n = rng.randint(1, 4)
            a = {tuple(rng.randint(0, 4) for _ in range(n)): rng.randint(-9, 9) for _ in range(rng.randint(0, 12))}
            b = {tuple(rng.randint(0, 4) for _ in range(n)): rng.randint(-9, 9) for _ in range(rng.randint(0, 12))}
            a = {e: c for e, c in a.items() if c}
            b = {e: c for e, c in b.items() if c}
            self.assertEqual(mpoly.mul(a, b), _naive_mul(a, b))
            self.assertEqual(mpoly.mul(a, b, modulus=7), _naive_mul(a, b, 7))
        half = {(1, 0): Fraction(1, 2)}
        self.assertEqual(mpoly.mul(half, half), {(2, 0): Fraction(1, 4)})

    def test_powers_and_text(self):
        x_plus_y = {(1, 0): 1, (0, 1): 1}
        self.assertEqual(mpoly.power(x_plus_y, 7, modulus=7), {(7, 0): 1, (0, 7): 1})
        self.assertEqual(mpoly.to_string(mpoly.power(x_plus_y, 7, modulus=7), ["x", "y"], modulus=7),
                         "x^7 + y^7 (mod 7)")
        self.assertEqual(len(mpoly.power({(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1, (0, 0, 0): 1}, 5)), 56)
        self.assertEqual(mpoly.power(x_plus_y, 0), {(0, 0): 1})
        self.assertEqual(mpoly.to_string({(2, 1): 3, (0, 0): -1}), "3*x1^2*x2 - 1")
        self.assertEqual(mpoly.to_string({(1, 0): Fraction(-1, 2)}, ["a", "b"]), "-1/2*a")
        self.assertEqual(mpoly.to_string({}), "0")
        self.assertEqual(mpoly.to_string({}, ["x", "y"]), "0")

    def test_derivative_and_evaluate(self):
        cube = mpoly.power({(1, 0): 1, (0, 1): -1}, 3)  # (x − y)³
        self.assertEqual(mpoly.derivative(cube, 0), mpoly.mul({(0, 0): 3}, mpoly.power({(1, 0): 1, (0, 1): -1}, 2)))
        self.assertEqual(mpoly.derivative({(7, 1): 1}, 0, modulus=7), {})
        # Zero has every number of variables: x differentiated three times.
        self.assertEqual(mpoly.derivative(mpoly.derivative(mpoly.derivative({(1,): 1}, 0), 0), 0), {})
        self.assertEqual(mpoly.derivative({}, 5), {})
        self.assertEqual(mpoly.evaluate(cube, [5, 2]), 27)
        self.assertEqual(mpoly.evaluate(cube, [Fraction(1, 2), 0]), Fraction(1, 8))
        self.assertEqual(mpoly.evaluate(cube, [5, 2], modulus=7), 6)
        self.assertEqual(mpoly.evaluate({}, [1, 2]), 0)

    def test_division_and_gcd(self):
        x_plus_y = {(1, 0): 1, (0, 1): 1}
        square = mpoly.power(x_plus_y, 2)
        self.assertEqual(mpoly.divide(square, x_plus_y), x_plus_y)
        self.assertIsNone(mpoly.divide({(1, 0): 3}, {(1, 0): 2}))
        self.assertEqual(mpoly.divide({(1, 0): 3}, {(1, 0): 2, (0, 0): 0}), None)
        self.assertEqual(mpoly.divide({(1, 0): Fraction(3, 2)}, {(1, 0): 2}), {(0, 0): Fraction(3, 4)})
        self.assertIsNone(mpoly.divide({(1, 1): 1, (0, 0): 1}, {(1, 0): 1}))
        self.assertEqual(mpoly.divide({}, x_plus_y), {})
        self.assertEqual(mpoly.gcd({(2, 0): 1, (0, 2): -1}, square), x_plus_y)
        self.assertEqual(mpoly.gcd({(1, 0): -6, (0, 0): -6}, {(1, 0): 4, (0, 0): 4}), {(1, 0): 2, (0, 0): 2})
        self.assertEqual(mpoly.gcd({(1, 0): Fraction(1, 2)}, {(1, 1): 3}), {(1, 0): 1})
        self.assertEqual(mpoly.gcd({(1, 0): 3, (0, 0): 1}, {(1, 0): 2, (0, 0): 4}, modulus=5), {(1, 0): 1, (0, 0): 2})
        self.assertEqual(mpoly.gcd({}, {}), {})
        # In one variable modulo a word prime, the polynomial of high degree is reduced term by term: no word per
        # degree (here a billion) and no trial division.
        self.assertEqual(mpoly.gcd({(10**9,): 1, (0,): -1}, {(1,): 1, (0,): -1}, modulus=65537), {(1,): 1, (0,): 65536})
        rng = random.Random(9)
        for _ in range(20):
            g, a, b = ({(rng.randint(0, 2), rng.randint(0, 2), rng.randint(0, 2)): rng.randint(-5, 5)
                        for _ in range(rng.randint(1, 4))} for _ in range(3))
            g, a, b = ({e: c for e, c in p.items() if c} or {(0, 0, 0): 1} for p in (g, a, b))
            ga, gb = mpoly.mul(g, a), mpoly.mul(g, b)
            h = mpoly.gcd(ga, gb)
            self.assertIsNotNone(mpoly.divide(ga, h))
            self.assertIsNotNone(mpoly.divide(gb, h))
            self.assertIsNotNone(mpoly.divide(h, g))
            self.assertEqual(mpoly.divide(ga, g), a)

    def test_sparse_divisibility(self):
        # x^(10^8) - 1 and x - 1 over Z and Q: the candidate is confirmed from the remainder, in a few words, not from
        # a quotient of 10^8 terms (8 GB).
        big = 10**8
        self.assertEqual(mpoly.gcd({(big,): 1, (0,): -1}, {(1,): 1, (0,): -1}), {(1,): 1, (0,): -1})
        self.assertEqual(mpoly.gcd({(big + 1,): 1, (0,): -1}, {(2,): 1, (0,): -1}), {(1,): 1, (0,): -1})
        self.assertEqual(mpoly.gcd({(big,): Fraction(1, 3), (0,): Fraction(-1, 3)}, {(1,): 2, (0,): -2}),
                         {(1,): 1, (0,): -1})

    def test_wide_degrees(self):
        # Exponents past 2^32, which a 32-bit size_t cannot hold: modulo 7, x^(2^32) - 1 and x - 1 have the GCD x - 1,
        # x^(2^32 + 1) - x^3 and x^2 - 1 the GCD x^2 - 1, x^(2^33) + 1 and x + 1 none.
        wide = 2**32
        self.assertEqual(mpoly.gcd({(wide,): 1, (0,): -1}, {(1,): 1, (0,): -1}, modulus=7), {(1,): 1, (0,): 6})
        self.assertEqual(mpoly.gcd({(wide + 1,): 1, (3,): -1}, {(2,): 1, (0,): -1}, modulus=7), {(2,): 1, (0,): 6})
        self.assertEqual(mpoly.gcd({(2 * wide,): 1, (0,): 1}, {(1,): 1, (0,): 1}, modulus=7), {(0,): 1})
        # x^(2^32 + 2) + x^5000 - 2 and x - 1: a cut degree's dense form had no room for x^5000.
        self.assertEqual(mpoly.gcd({(wide + 2,): 1, (5000,): 1, (0,): -2}, {(1,): 1, (0,): -1}, modulus=7),
                         {(1,): 1, (0,): 6})
        # A multiplicity of 2^32, which a 32-bit size_t cannot hold: refused there, never wrapped to 0.
        for modulus, one in ((None, 1), (None, Fraction(1, 2)), (7, 1)):
            for y in ((), (1,)):
                power = {(wide, *y): one}
                if sys.maxsize >= wide:
                    factors = [({(1, *(0 for _ in y)): 1}, wide)] + [({(0, 1): 1}, 1) for _ in y]
                    self.assertEqual(mpoly.factor(power, modulus=modulus), (one, factors))
                else:
                    with self.assertRaises(OverflowError):
                        mpoly.factor(power, modulus=modulus)
        # Where the dense form of a polynomial in one variable cannot be made, the answer is refused, never taken
        # from a cut degree: everywhere past the largest array (degree 2^62), on a 32-bit build from 2^32 on.
        # (x^n + 2)(x - 1) and (x^n + 2)(x + 1), whose GCD is x^n + 2, in one variable and times y; x^(n + 1) - 1
        # factored, of which a cut degree kept x - 1 alone; x^(n + 2) + x^5000 - 2 factored.
        sizes = [2**62] if sys.maxsize >= wide else [2**62, wide]
        for n in sizes:
            for modulus, one in ((None, 1), (None, Fraction(1, 2)), (7, 1)):
                for y in ((), (1,)):
                    minus = {(n + 1, *y): one, (n, *y): -one, (1, *y): 2 * one, (0, *y): -2 * one}
                    plus = {(n + 1, *y): one, (n, *y): one, (1, *y): 2 * one, (0, *y): 2 * one}
                    with self.assertRaises(OverflowError):
                        mpoly.gcd(minus, plus, modulus=modulus)
                with self.assertRaises(OverflowError):
                    mpoly.factor({(n + 1,): one, (0,): -one}, modulus=modulus)
                with self.assertRaises(OverflowError):
                    mpoly.factor({(n + 2,): one, (5000,): one, (0,): -2 * one}, modulus=modulus)

    def test_groebner(self):
        circle = [{(2, 0): 1, (0, 2): 1, (0, 0): -1}, {(1, 0): 1, (0, 1): -1}]
        self.assertEqual(mpoly.groebner(circle, order="lex"),
                         [{(1, 0): 1, (0, 1): -1}, {(0, 2): 1, (0, 0): Fraction(-1, 2)}])
        basis = mpoly.groebner(circle, order="lex")
        self.assertEqual(mpoly.reduce({(3, 0): 1}, basis, order="lex"), {(0, 1): Fraction(1, 2)})
        self.assertEqual(mpoly.reduce({(2, 0): 2, (0, 0): -1}, basis, order="lex"), {})
        # A-34: modulo a composite, the normal form serves while the leading coefficients are units.
        self.assertEqual(mpoly.reduce({(1,): 1}, [{(1,): 1, (0,): 1}], modulus=6), {(0,): 5})
        with self.assertRaises(ValueError):
            mpoly.reduce({(1,): 1}, [{(1,): 2, (0,): 1}], modulus=6)
        self.assertEqual(mpoly.groebner([{(1, 1): 1, (0, 0): -1}, {(1, 0): 1}]), [{(0, 0): 1}])
        self.assertEqual(mpoly.groebner([{}]), [])
        self.assertEqual(mpoly.groebner([{(1, 0): 3, (0, 1): 1}], modulus=7), [{(1, 0): 1, (0, 1): 5}])
        with self.assertRaises(ValueError):
            mpoly.groebner(circle, order="revlex")
        with self.assertRaises(ValueError):
            mpoly.groebner([{(1,): 2}], modulus=6)
        # A composite modulus is refused even where every coefficient met is a unit, and by the GCD: modulo 6 it
        # once answered 1 for 2 and 4.
        with self.assertRaises(ValueError):
            mpoly.groebner([{(1,): 1, (0,): 1}], modulus=6)
        with self.assertRaises(ValueError):
            mpoly.gcd({(0,): 2}, {(0,): 4}, modulus=6)
        with self.assertRaises(ValueError):
            mpoly.gcd({(1,): 2}, {(1,): 4}, modulus=6)

    def test_factor(self):
        x_plus_y, x_minus_y = {(1, 0): 1, (0, 1): 1}, {(1, 0): 1, (0, 1): -1}
        square = mpoly.power(x_plus_y, 2)
        unit, factors = mpoly.factor(mpoly.mul({(0, 0): -6}, mpoly.mul(square, x_minus_y)))
        self.assertEqual(unit, -6)
        self.assertEqual(factors, [(x_plus_y, 2), (x_minus_y, 1)])
        unit, factors = mpoly.factor({(2, 0): Fraction(1, 2), (0, 2): Fraction(-1, 2), (0, 0): Fraction(0)})
        self.assertEqual(unit, Fraction(1, 2))
        self.assertEqual(sorted(sorted(f.items()) for f, _ in factors), sorted([sorted(x_plus_y.items()), sorted(x_minus_y.items())]))
        self.assertEqual(mpoly.factor({}), (0, []))
        self.assertEqual(mpoly.factor({(0, 0, 0): 5}), (5, []))
        with self.assertRaises(ValueError):
            mpoly.factor({(1, 0): 1, (1,): 1})
        # GF(7): (x + y)^2 (x - y) times 3, the factors monic; GF(3): a cube, x^3 - y irreducible; a composite.
        unit, factors = mpoly.factor({(3, 0): 3, (2, 1): 3, (1, 2): 4, (0, 3): 4}, 7)
        self.assertEqual(unit, 3)
        self.assertEqual(sorted((sorted(f.items()), m) for f, m in factors),
                         sorted([(sorted({(1, 0): 1, (0, 1): 1}.items()), 2), (sorted({(1, 0): 1, (0, 1): 6}.items()), 1)]))
        self.assertEqual(mpoly.factor({(3, 0): 1, (0, 3): 1}, 3), (1, [({(1, 0): 1, (0, 1): 1}, 3)]))
        self.assertEqual(mpoly.factor({(3, 0): 1, (0, 1): 2}, 3), (1, [({(3, 0): 1, (0, 1): 2}, 1)]))
        with self.assertRaises(ValueError):
            mpoly.factor({(1, 0): 1, (0, 1): 1}, 6)
        # The audit's A-37 over GF(31), irreducible: x^30 - 1 at every y (30 factors, 6·10^8 subsets to recombine),
        # y^31 - y + 1 at x = 0, found by taking each of the 31 points.
        artin = {(30, 0): 1, (0, 0): 30, (0, 31): 30, (0, 1): 1}
        start = time.perf_counter()
        self.assertEqual(mpoly.factor(artin, 31), (1, [(artin, 1)]))
        self.assertLess(time.perf_counter() - start, 10.0)

    def test_against_sympy(self):
        try:
            import sympy  # pylint: disable=import-outside-toplevel
        except ImportError:  # pragma: no cover - the oracle is optional
            self.skipTest("sympy is not installed")
        x, y, z = sympy.symbols("x y z")
        f = sympy.Poly((x + 2 * y - 3 * z + 1) ** 4 * (x * y - z ** 2 + 5), x, y, z)
        g = sympy.Poly((y - x + z) ** 3 - 7, x, y, z)
        ours = mpoly.mul({e: int(c) for e, c in f.as_dict().items()}, {e: int(c) for e, c in g.as_dict().items()})
        self.assertEqual(ours, {e: int(c) for e, c in (f * g).as_dict().items()})
        h = sympy.Poly((x * y - z + 2) ** 2 * (x - 3), x, y, z)
        theirs = (f * h).gcd(g * h)
        ours = mpoly.gcd(mpoly.mul({e: int(c) for e, c in f.as_dict().items()}, {e: int(c) for e, c in h.as_dict().items()}),
                         mpoly.mul({e: int(c) for e, c in g.as_dict().items()}, {e: int(c) for e, c in h.as_dict().items()}))
        self.assertEqual(ours, {e: int(c) for e, c in theirs.as_dict().items()})
        u = sympy.symbols("u0:4")
        katsura = [u[0] + 2 * u[1] + 2 * u[2] + 2 * u[3] - 1]
        U = lambda i: u[abs(i)] if abs(i) <= 3 else 0  # noqa: E731
        for k in range(3):
            katsura.append(sympy.expand(sum(U(l) * U(k - l) for l in range(-3, 4)) - U(k)))
        theirs = sympy.groebner(katsura, *u, order="grevlex", domain=sympy.QQ)
        product = sympy.Poly(sympy.expand((x * y - z + 2) ** 2 * (x ** 2 - 3 * y * z) * (x + y + z) * -4), x, y, z)
        unit, factors = mpoly.factor({e: int(c) for e, c in product.as_dict().items()})
        theirs_unit, theirs_factors = product.factor_list()
        self.assertEqual(abs(unit), abs(int(theirs_unit)))
        self.assertEqual(sorted((sorted(f.items()), m) for f, m in factors),
                         sorted((sorted((e, int(c) * (1 if g.LC() > 0 else -1)) for e, c in g.as_dict().items()), m)
                                for g, m in theirs_factors))
        ours = mpoly.groebner([{e: int(c) for e, c in sympy.Poly(f, *u).as_dict().items()} for f in katsura])
        self.assertEqual(sorted(map(sorted, (p.items() for p in ours))),
                         sorted(map(sorted, ({e: Fraction(int(c.numerator), int(c.denominator))
                                              for e, c in sympy.Poly(g, *u, domain=sympy.QQ).as_dict().items()}.items()
                                             for g in theirs.exprs))))

    def test_errors(self):
        with self.assertRaises(ValueError):
            mpoly.mul({(1, 0): 1}, {(1,): 1})
        with self.assertRaises(ValueError):
            mpoly.mul({(-1, 0): 1}, {(1, 0): 1})
        with self.assertRaises(ValueError):
            mpoly.power({(1,): 1}, -1)
        with self.assertRaises(ValueError):
            mpoly.derivative({(1, 0): 1}, 2)
        with self.assertRaises(ValueError):
            mpoly.evaluate({(1, 0): 1}, [1])
        with self.assertRaises(ValueError):
            mpoly.to_string({(1, 0): 1}, ["x"])
        with self.assertRaises(OverflowError):
            mpoly.mul({(2**62,): 1}, {(2**62,): 1})
        with self.assertRaises(OverflowError):
            mpoly.mul({(2**64,): 1}, {(1,): 1})
        with self.assertRaises(ValueError):
            mpoly.mul({(1,): 1}, {(1,): 1}, modulus=0)
        with self.assertRaises(ZeroDivisionError):
            mpoly.divide({(1,): 1}, {})
        with self.assertRaises(ValueError):
            mpoly.divide({(1,): 1}, {(1,): 2}, modulus=6)


if __name__ == "__main__":
    unittest.main()
