"""Ctrl-C stops the long computations of the polynomial, lattice and multivariate layers: past a size test the work
runs on a thread of its own that polls a stop flag, so the keystroke (simulated by interrupt_main) ends it at once."""

import _thread
import math
import random
import threading
import time
import unittest

from algebraical import matrix, mpoly, poly


def swinnerton_dyer(primes):
    """The minimal polynomial of the sum of the square roots of the primes, irreducible, of degree 2^len(primes),
    whose factors modulo every prime have degree at most 2: van Hoeij's worst case."""
    f = [0, 1]
    for p in primes:
        even = [0] * len(f)
        odd = [0] * len(f)
        for m, c in enumerate(f):
            for j in range(m + 1):
                e = m - j
                (even if e % 2 == 0 else odd)[j] += c * math.comb(m, j) * p ** (e // 2)

        def square(a):
            out = [0] * (2 * len(a) - 1)
            for i, x in enumerate(a):
                for j, y in enumerate(a):
                    out[i + j] += x * y
            return out

        f = [a - p * b for a, b in zip(square(even), square(odd))]
    return f


class TestInterrupt(unittest.TestCase):
    def interrupted(self, call):
        timer = threading.Timer(0.3, _thread.interrupt_main)
        start = time.monotonic()
        timer.start()
        with self.assertRaises(KeyboardInterrupt):
            call()
        timer.join()
        self.assertLess(time.monotonic() - start, 30)

    def test_lattice(self):
        # 40 vectors with 1500-bit entries: seconds of reduction.
        rng = random.Random(1)
        basis = [[int(i == j) for j in range(40)] + [rng.getrandbits(1500)] for i in range(40)]
        for call in (
            lambda: matrix.lll(basis),
            lambda: matrix.lll_with_transform(basis),
            lambda: matrix.lll_floating(basis),
            lambda: matrix.lll_floating_with_transform(basis),
        ):
            self.interrupted(call)

    def test_factor_and_roots(self):
        sd = swinnerton_dyer([2, 3, 5, 7, 11, 13, 17])  # degree 128
        self.interrupted(lambda: poly.factor(sd))
        rng = random.Random(3)
        dense = [rng.randint(-(10**30), 10**30) for _ in range(61)]
        self.interrupted(lambda: poly.complex_roots(dense, 20000))
        self.interrupted(lambda: poly.real_roots(swinnerton_dyer([2, 3, 5, 7, 11]), 200000))
        # A slow-sized call that ends answers as usual.
        self.assertEqual(poly.factor(swinnerton_dyer([2, 3])), (1, [(swinnerton_dyer([2, 3]), 1)]))

    def test_mpoly_gcd(self):
        rng = random.Random(2)

        def dense(d):
            return {
                (i, j, k): rng.randint(-(10**40), 10**40)
                for i in range(d)
                for j in range(d - i)
                for k in range(d - i - j)
            }

        g, a, b = dense(22), dense(22), dense(22)  # seconds of modular images
        x, y = mpoly.mul(g, a), mpoly.mul(g, b)
        self.interrupted(lambda: mpoly.gcd(x, y))


if __name__ == "__main__":
    unittest.main()
