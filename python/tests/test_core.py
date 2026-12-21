"""The package and the crossing of Python's int into the C++ integer and back, at every size and sign."""
import os
import random
import unittest

import algebraical
from algebraical import integer


class Index:
    """An object that is no int but has __index__, as NumPy's integers."""

    def __init__(self, value):
        self.value = value

    def __index__(self):
        return self.value


class TestPackage(unittest.TestCase):
    def test_version(self):
        self.assertEqual(algebraical._algebraical.version(), algebraical.__version__)

    def test_include(self):
        self.assertTrue(os.path.isfile(os.path.join(algebraical.get_include(), "algebraical", "algebraical.hpp")))

    def test_submodules(self):
        self.assertIs(algebraical.ntheory, __import__("algebraical.ntheory").ntheory)
        with self.assertRaises(AttributeError):
            _ = algebraical.nothing


class TestConversion(unittest.TestCase):
    def round_trip(self, n):
        # gcdext(n, 0) is (|n|, sign(n), 0): n crosses in and |n| comes back.
        g, s, t = integer.gcdext(n, 0)
        self.assertEqual((g, s * g, t), (abs(n), n, 0))

    def test_boundaries(self):
        for n in (0, 1, -1, 2**31, 2**63 - 1, 2**63, -2**63, -2**63 - 1, 2**64 - 1, 2**64, -2**64, 2**128 - 1,
                  -(2**128)):
            self.round_trip(n)

    def test_random_sizes(self):
        rng = random.Random(1)
        for bits in (1, 7, 63, 64, 65, 127, 128, 129, 1000, 10000, 100000):
            for _ in range(5):
                self.round_trip(rng.getrandbits(bits) * rng.choice((1, -1)))

    def test_index_and_bool(self):
        self.assertEqual(integer.iroot(Index(2**90), 3), 2**30)
        self.assertEqual(integer.iroot(True, 5), 1)

    def test_type_errors(self):
        for bad in (1.5, "12", None, [1]):
            with self.assertRaises(TypeError):
                integer.iroot(bad, 2)

    def test_index_errors_kept(self):
        # An error __index__ raises itself is not masked as a TypeError.
        class Failing:
            def __index__(self):
                raise ValueError("own")

        with self.assertRaisesRegex(ValueError, "own"):
            integer.iroot(Failing(), 2)


class TestInteger(unittest.TestCase):
    def test_against_python(self):
        rng = random.Random(2)
        for _ in range(300):
            n = rng.getrandbits(rng.choice((10, 64, 200, 2000)))
            k = rng.randrange(1, 12)
            r = integer.iroot(n, k)
            self.assertTrue(r**k <= n < (r + 1) ** k)
            s, rem = integer.isqrt_rem(n)
            self.assertEqual((s * s + rem, s), (n, __import__("math").isqrt(n)))
            self.assertEqual(integer.is_perfect_square(n), s * s == n)
            self.assertTrue(integer.is_perfect_square(n * n))
            a, b = rng.getrandbits(300) - 2**299, rng.getrandbits(200) - 2**199
            g, x, y = integer.gcdext(a, b)
            self.assertEqual((g, x * a + y * b), (__import__("math").gcd(a, b), g))

    def test_domains(self):
        self.assertEqual(integer.iroot(-27, 3), -3)
        with self.assertRaises(ValueError):
            integer.iroot(-16, 2)
        with self.assertRaises(ValueError):
            integer.iroot(16, 0)
        with self.assertRaises(ValueError):
            integer.isqrt_rem(-1)
        self.assertFalse(integer.is_perfect_square(-4))


if __name__ == "__main__":
    unittest.main()
