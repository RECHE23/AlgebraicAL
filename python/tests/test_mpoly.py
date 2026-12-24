"""algebraical.mpoly: sparse multivariate polynomials as dicts, over the integers, the rationals and the residues."""
import random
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
        self.assertEqual(mpoly.evaluate(cube, [5, 2]), 27)
        self.assertEqual(mpoly.evaluate(cube, [Fraction(1, 2), 0]), Fraction(1, 8))
        self.assertEqual(mpoly.evaluate(cube, [5, 2], modulus=7), 6)
        self.assertEqual(mpoly.evaluate({}, [1, 2]), 0)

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


if __name__ == "__main__":
    unittest.main()
