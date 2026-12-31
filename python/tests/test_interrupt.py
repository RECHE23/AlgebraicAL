"""Ctrl-C stops the long computations of the polynomial, lattice, matrix, multivariate and real layers (GCDs, Gröbner
bases, normal forms, eliminations, series) and the algebraic numbers: past a size test the work runs on a thread of
its own that polls a stop flag, so the keystroke (simulated by interrupt_main) ends it at once."""

import _thread
import math
import random
import threading
import time
import unittest
from fractions import Fraction

from algebraical import matrix, mpoly, poly, real
from algebraical.algebraic import ComplexAlgebraic, RealAlgebraic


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
    def interrupted(self, call, delay=0.3, limit=30):
        timer = threading.Timer(delay, _thread.interrupt_main)
        start = time.monotonic()
        timer.start()
        with self.assertRaises(KeyboardInterrupt):
            call()
        timer.join()
        self.assertLess(time.monotonic() - start, limit)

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

    def test_mpoly_gcd_word_prime(self):
        # Modulo 65537, x^(2^62) - 1 and x^20000 + 3x - 1: x^(2^62) by 62 squarings modulo a polynomial of degree
        # 20 000, each some 4·10^8 products (a minute in all), polled at each row of each product.
        f = {(2**62,): 1, (0,): -1}
        g = {(20000,): 1, (1,): 3, (0,): -1}
        self.interrupted(lambda: mpoly.gcd(f, g, 65537), limit=5)

    def test_small_field_factor(self):
        # Over GF(2), x^2 + x·y^1000 + x·y + 1: no point in x, two in y, whose images split into dozens of factors;
        # and a univariate factorisation over GF(2) of degree 1000 (15 s).
        self.interrupted(lambda: mpoly.factor({(2, 0): 1, (1, 1000): 1, (1, 1): 1, (0, 0): 1}, 2))
        self.interrupted(lambda: poly.factor([1] + [0] * 999 + [1, 1], modulus=2))

    def test_integer_mpoly_factor(self):
        # x^2 - y^10000 over Z: the lifting in y, dense; the proven bound's prime (20 000 bits) only if the first fails.
        self.interrupted(lambda: mpoly.factor({(2, 0): 1, (0, 10000): -1}))

    def test_mpoly_groebner(self):
        # Cyclic-7 over Q in grevlex (F4's images and their proof), cyclic-8 modulo 32003 (F4 alone), Katsura-7 over Q
        # in lex (the probe, the graded basis, FGLM's images and their proof): seconds each.
        self.interrupted(lambda: mpoly.groebner(cyclic(7)))
        self.interrupted(lambda: mpoly.groebner(cyclic(8), modulus=32003))
        self.interrupted(lambda: mpoly.groebner(katsura(7), order="lex"))
        # Buchberger's algorithm, modulo a prime past 2**62: Katsura-7, seconds.
        self.interrupted(lambda: mpoly.groebner(katsura(7), modulus=2**63 - 25))

    def test_matrices(self):
        # A-01: each elimination of the matrices, on entries large enough for seconds of work.
        rng = random.Random(2)
        big = [[rng.getrandbits(200) for _ in range(200)] for _ in range(200)]
        wide = [[rng.getrandbits(200) for _ in range(150)] for _ in range(150)]
        fractions = [[Fraction(rng.randrange(-99, 100), rng.randrange(1, 100)) for _ in range(120)] for _ in range(120)]
        lattice = [[rng.getrandbits(100) for _ in range(60)] for _ in range(60)]
        for call in (
            lambda: matrix.det(big),
            lambda: matrix.rank(wide),
            lambda: matrix.rref(fractions),
            lambda: matrix.kernel(fractions),
            lambda: matrix.inverse(fractions),
            lambda: matrix.solve(fractions, [[1]] * 120),
            lambda: matrix.charpoly(big),
            lambda: matrix.hermite(lattice),
            lambda: matrix.hermite_with_transform(lattice),
            lambda: matrix.smith(lattice),
        ):
            self.interrupted(call)

    def test_residue_polynomials_and_powers(self):
        # A-01: modulo a prime of 300 bits, the roots, the irreducibility test and the square-free decomposition of a
        # polynomial of degree 3000; the power of a polynomial in four variables.
        rng = random.Random(3)
        prime = 2**300 - 153
        f = [rng.randrange(prime) for _ in range(3000)] + [1]
        for call in (
            lambda: poly.roots(f, prime),
            lambda: poly.is_irreducible(f, prime),
            lambda: poly.square_free(poly.mul(f, f, prime), prime),
        ):
            self.interrupted(call)
        # The 3000 roots 1, ..., 3000: the power that splits them, a second as long as the first, polls too.
        linear = [[-i, 1] for i in range(1, 3001)]
        while len(linear) > 1:
            linear = [poly.mul(linear[i], linear[i + 1], prime) if i + 1 < len(linear) else linear[i]
                      for i in range(0, len(linear), 2)]
        split = linear[0]
        for delay in (0.3, 1.5, 3.0):
            self.interrupted(lambda: poly.roots(split, prime), delay)
        sum_of_variables = {(1, 0, 0, 0): 1, (0, 1, 0, 0): 1, (0, 0, 1, 0): 1, (0, 0, 0, 1): 1, (0, 0, 0, 0): 1}
        self.interrupted(lambda: mpoly.power(sum_of_variables, 80))

    def test_reals(self):
        # A-01: the functions of the reals, correctly rounded or of a ball: at 300 000 bits each elementary function
        # takes seconds, the gamma family at 20 000 bits.
        bits = 300_000
        x, y, g = real.BigFloat("3.3", bits), real.BigFloat("0.7", bits), real.BigFloat("12.3", 20_000)
        for call in (
            lambda: real.exp(x, bits),
            lambda: real.log(x, bits),
            lambda: real.sin(x, bits),
            lambda: real.atan(x, bits),
            lambda: real.asin(y, bits),
            lambda: real.sinh(x, bits),
            lambda: real.atanh(y, bits),
            lambda: real.erf(y, bits),
            lambda: real.pi(20_000_000),
            lambda: real.Ball.pi(20_000_000),
            lambda: real.Ball.log_two(5_000_000),
            lambda: real.gamma(g, 20_000),
            lambda: real.lgamma(-g, 20_000),
            lambda: real.digamma(g, 20_000),
            lambda: real.exp(real.Ball(x, 0, bits), bits),
            lambda: real.gamma(real.Ball(g, 2**-100, 20_000), 20_000),
        ):
            self.interrupted(call)

    def test_algebraic_numbers(self):
        # A-01: sums, products and quotients of algebraic numbers, of degree 20 (seconds: resultants of degree 400,
        # their factorisation and the isolation of their roots) or complex of degree 8 (seconds to tens of seconds);
        # the roots of a polynomial of degree 128.
        def eisenstein(degree, p):
            return [-p, -p] + [0] * (degree - 2) + [1]

        a, b = RealAlgebraic.roots(eisenstein(20, 2))[-1], RealAlgebraic.roots(eisenstein(20, 3))[-1]
        z, w = ComplexAlgebraic.from_index(eisenstein(8, 2), 2), ComplexAlgebraic.from_index(eisenstein(8, 3), 3)
        sd = swinnerton_dyer([2, 3, 5, 7, 11, 13, 17])
        for call in (
            lambda: a + b,
            lambda: a * b,
            lambda: a / b,
            lambda: RealAlgebraic.roots(sd),
            lambda: z + w,
            lambda: z * w,
            lambda: (z + 1).real,
            lambda: ComplexAlgebraic.roots(sd),
        ):
            self.interrupted(call)

    def test_mpoly_divide(self):
        # (1 + w + x + y + z)^40 by its 20th power: 135 751 terms by 10 626, some 25 s, polled at each term; the
        # call stops long before it would end.
        linear = {(0, 0, 0, 0): 1, (1, 0, 0, 0): 1, (0, 1, 0, 0): 1, (0, 0, 1, 0): 1, (0, 0, 0, 1): 1}
        a, b = mpoly.power(linear, 40), mpoly.power(linear, 20)
        self.interrupted(lambda: mpoly.divide(a, b), limit=5)

    def test_algebraic_conversions(self):
        # A real root of x^7 - x - 3 to 4 000 000 bits (some 30 s) and to 600 000 digits (18 s), a complex one to
        # 4 000 000 bits (15 s); sqrt(2) against sqrt(2) + 2^-1000000 (13 s): each stops at a refinement, long before
        # it would end.
        x = RealAlgebraic.roots([-3, -1, 0, 0, 0, 0, 0, 1])[0]
        z = ComplexAlgebraic.from_index([-3, -1, 0, 0, 0, 0, 0, 1], 2)
        root2 = RealAlgebraic.roots([-2, 0, 1])[1]
        near = root2 + Fraction(1, 2**1000000)
        for call in (
            lambda: x.to_ball(4000000),
            lambda: x.to_string(600000),
            lambda: z.to_ball(4000000),
            lambda: root2 < near,
        ):
            self.interrupted(call, limit=5)

    def test_mpoly_reduce(self):
        # x^3000000 by x − y: three million steps, each of one term; the GIL released, so another thread advances.
        f, basis = {(3000000, 0): 1}, [{(1, 0): 1, (0, 1): -1}]
        self.interrupted(lambda: mpoly.reduce(f, basis))
        ticks = [0]
        done = threading.Event()

        def count():
            while not done.is_set():
                ticks[0] += 1
                time.sleep(0.01)

        counter = threading.Thread(target=count)
        counter.start()
        try:
            self.assertEqual(mpoly.reduce({(30000, 0): 1}, basis), {(0, 30000): 1})
            seen = ticks[0]
            mpoly.reduce({(400000, 0): 1}, basis)
            self.assertGreater(ticks[0], seen)
        finally:
            done.set()
            counter.join()


def cyclic(n):
    """The cyclic-n system: the elementary symmetric sums of x0..x(n-1) taken cyclically, the last one less 1."""
    out = []
    for k in range(1, n):
        terms = {}
        for i in range(n):
            e = [0] * n
            for j in range(k):
                e[(i + j) % n] += 1
            terms[tuple(e)] = terms.get(tuple(e), 0) + 1
        out.append(terms)
    out.append({tuple([1] * n): 1, tuple([0] * n): -1})
    return out


def katsura(n):
    """Katsura-n in n + 1 variables u0..un: sum over l of u|l|·u|m−l| = um for m < n, and u0 + 2·(u1 + … + un) = 1."""

    def var(i):
        return tuple(int(j == i) for j in range(n + 1))

    def mul(a, b):
        return tuple(x + y for x, y in zip(a, b))

    out = []
    for m in range(n):
        terms = {}
        for l in range(-n, n + 1):
            if abs(l) <= n and abs(m - l) <= n:
                e = mul(var(abs(l)), var(abs(m - l)))
                terms[e] = terms.get(e, 0) + 1
        terms[var(m)] = terms.get(var(m), 0) - 1
        out.append({e: c for e, c in terms.items() if c != 0})
    last = {var(0): 1, tuple([0] * (n + 1)): -1}
    for i in range(1, n + 1):
        last[var(i)] = 2
    out.append(last)
    return out



if __name__ == "__main__":
    unittest.main()
