"""Number theory against references written here: trial division, Euler's criterion, brute force over small
moduli, and the identities the functions satisfy on large numbers. The GIL is released while factor runs."""
import _thread
import math
import random
import threading
import time
import unittest

from algebraical import ntheory


def trial_prime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


def trial_factor(n):
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


class TestPrimes(unittest.TestCase):
    def test_small(self):
        for n in range(-5, 20000):
            self.assertEqual(ntheory.is_prime(n), trial_prime(n), n)
        self.assertEqual(ntheory.primes_up_to(30), [2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
        self.assertEqual(ntheory.primes_up_to(-3), [])
        self.assertEqual(len(ntheory.primes_up_to(10**6)), 78498)

    def test_large(self):
        for p in (2**61 - 1, 2**89 - 1, 2**127 - 1, 2**521 - 1, 18446744073709551557, 10**30 + 57):
            self.assertTrue(ntheory.is_prime(p))
        for c in (3825123056546413051, 318665857834031151167461, 3317044064679887385961981, 2**128 + 1,
                  (2**61 - 1) * (2**89 - 1), (10**30 + 57) ** 2, 561, 2**512 - 1):
            self.assertFalse(ntheory.is_prime(c))

    def test_neighbours(self):
        self.assertEqual(ntheory.next_prime(-10), 2)
        self.assertEqual(ntheory.next_prime(10**30), 10**30 + 57)
        self.assertEqual(ntheory.prev_prime(10**30 + 57), 10**30 - 11)
        with self.assertRaises(ValueError):
            ntheory.prev_prime(2)
        rng = random.Random(6)
        for _ in range(50):
            n = rng.getrandbits(rng.choice((20, 64, 160)))
            p = ntheory.next_prime(n)
            self.assertTrue(p > n and ntheory.is_prime(p))
            self.assertFalse(any(ntheory.is_prime(m) for m in range(n + 1, p)))


class TestSymbols(unittest.TestCase):
    def test_jacobi_and_kronecker(self):
        for p in (3, 5, 7, 11, 101, 2**61 - 1):
            for a in range(-30, 30):
                euler = pow(a, (p - 1) // 2, p)
                self.assertEqual(ntheory.jacobi(a, p), 0 if euler == 0 else (1 if euler == 1 else -1))
        self.assertEqual(ntheory.jacobi(2, 15), 1)
        self.assertEqual(ntheory.kronecker(3, -8), -1)
        self.assertEqual(ntheory.kronecker(2, 0), 0)
        with self.assertRaises(ValueError):
            ntheory.jacobi(1, 4)


class TestFactor(unittest.TestCase):
    def test_small(self):
        self.assertEqual(ntheory.factor(1), {})
        for n in range(2, 5000):
            self.assertEqual(ntheory.factor(n), trial_factor(n))
        with self.assertRaises(ValueError):
            ntheory.factor(0)

    def test_products(self):
        rng = random.Random(7)
        for _ in range(60):
            primes = [ntheory.next_prime(rng.getrandbits(rng.choice((10, 20, 32)))) for _ in range(rng.randrange(1, 6))]
            primes.append(ntheory.next_prime(rng.getrandbits(rng.choice((10, 64, 128)))))
            n = math.prod(primes)
            expected = {}
            for p in primes:
                expected[p] = expected.get(p, 0) + 1
            self.assertEqual(ntheory.factor(n), dict(sorted(expected.items())))
        self.assertEqual(list(ntheory.factor(2**64 + 1).items()), [(274177, 1), (67280421310721, 1)])

    def test_arithmetic_functions(self):
        for n in range(1, 300):
            self.assertEqual(ntheory.totient(n), sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1))
            self.assertEqual(ntheory.divisors(n), [d for d in range(1, n + 1) if n % d == 0])
            self.assertEqual(sum(ntheory.moebius(d) for d in ntheory.divisors(n)), 1 if n == 1 else 0)
        self.assertEqual(ntheory.perfect_power(2**60), (2, 60))
        self.assertEqual(ntheory.perfect_power(10**18 + 3), (10**18 + 3, 1))
        with self.assertRaises(ValueError):
            ntheory.perfect_power(1)

    def test_threads(self):
        # Several threads factor at once (the GIL is released inside); each gets its own answer.
        numbers = [(2**61 - 1) * (2**31 - 1) * k for k in range(1, 9)]
        results = {}

        def work(n):
            results[n] = ntheory.factor(n)

        threads = [threading.Thread(target=work, args=(n,)) for n in numbers]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        for n in numbers:
            self.assertEqual(math.prod(p**e for p, e in results[n].items()), n)

    def test_interrupt(self):
        # Past 100 bits the work runs on a thread of its own that Ctrl-C stops: the product of two 200-bit primes
        # would take ECM far longer than this test; interrupt_main simulates the keystroke.
        p = ntheory.next_prime(2**200 + 12345)
        q = ntheory.next_prime(2**201 + 67890)
        for call in (lambda: ntheory.factor(p * q), lambda: ntheory.totient(p * q)):
            timer = threading.Timer(0.3, _thread.interrupt_main)
            start = time.monotonic()
            timer.start()
            with self.assertRaises(KeyboardInterrupt):
                call()
            timer.join()
            self.assertLess(time.monotonic() - start, 30)
        # The worker's own error crosses back, and a slow-sized call that ends answers as usual.
        with self.assertRaises(ValueError):
            ntheory.factor(-(2**200))
        self.assertEqual(ntheory.factor(2**128 + 1), {59649589127497217: 1, 5704689200685129054721: 1})


class TestModular(unittest.TestCase):
    def test_sqrt_mod(self):
        for p in (2, 3, 5, 13, 17, 97, 101, 257):
            for a in range(-3, p + 3):
                roots = [r for r in range(p) if (r * r - a) % p == 0]
                self.assertEqual(ntheory.sqrt_mod(a, p), roots[0] if roots else None)
        p = 998244353
        rng = random.Random(8)
        for _ in range(50):
            x = rng.randrange(p)
            r = ntheory.sqrt_mod(x * x, p)
            self.assertTrue(r * r % p == x * x % p and 2 * r <= p)
        with self.assertRaises(ValueError):
            ntheory.sqrt_mod(4, 15)

    def test_crt(self):
        self.assertEqual(ntheory.crt([2, 3, 2], [3, 5, 7]), (23, 105))
        self.assertEqual(ntheory.crt([1, 3], [4, 6]), (9, 12))
        self.assertIsNone(ntheory.crt([1, 2], [4, 6]))
        self.assertEqual(ntheory.crt([], []), (0, 1))
        with self.assertRaises(ValueError):
            ntheory.crt([1], [2, 3])
        with self.assertRaises(ValueError):
            ntheory.crt([1], [0])
        rng = random.Random(9)
        for _ in range(200):
            moduli = [rng.randrange(1, 13) for _ in range(rng.randrange(1, 4))]
            residues = [rng.randrange(-20, 20) for _ in moduli]
            lcm = math.lcm(*moduli)
            found = next((x for x in range(lcm) if all((x - r) % m == 0 for r, m in zip(residues, moduli))), None)
            self.assertEqual(ntheory.crt(residues, moduli), None if found is None else (found, lcm))


class TestGroup(unittest.TestCase):
    def test_small(self):
        for n in range(1, 30):
            units = [a for a in range(n) if math.gcd(a, n) == 1]
            orders = {}
            for a in units:
                k, x = 1, a % n
                while x != 1 % n:
                    x, k = x * a % n, k + 1
                orders[a] = k
                self.assertEqual(ntheory.multiplicative_order(a, n), k)
                self.assertEqual(ntheory.is_primitive_root(a, n), k == len(units))
            roots = [a for a in units if orders[a] == len(units)]
            self.assertEqual(ntheory.primitive_root(n), 0 if n == 1 else (roots[0] if roots else None))
            for a in range(n):
                for b in range(n):
                    found = next((x for x in range(2 * n + 2) if pow(b, x, n) == a), None)
                    self.assertEqual(ntheory.discrete_log(a, b, n), found)

    def test_interrupt(self):
        # A safe prime p = 2q + 1 of 90 bits: the logarithm modulo p takes Pollard's rho about 2^44 steps modulo q,
        # past 40 bits interruptible.
        q = ntheory.next_prime(2**89)
        while not ntheory.is_prime(2 * q + 1):
            q = ntheory.next_prime(q)
        p = 2 * q + 1
        g = ntheory.primitive_root(p)
        timer = threading.Timer(0.3, _thread.interrupt_main)
        start = time.monotonic()
        timer.start()
        with self.assertRaises(KeyboardInterrupt):
            ntheory.discrete_log(pow(g, 2**80 + 7, p), g, p)
        timer.join()
        self.assertLess(time.monotonic() - start, 30)

    def test_large(self):
        p = 2**127 - 1
        g = ntheory.primitive_root(2**61 - 1)
        self.assertEqual(g, 37)
        x = 1234567890123456789
        self.assertEqual(ntheory.discrete_log(pow(3, x, 998244353), 3, 998244353), x % 998244352)
        self.assertEqual(ntheory.multiplicative_order(2, p), 127)
        self.assertIsNone(ntheory.primitive_root(2**20))
        with self.assertRaises(ValueError):
            ntheory.multiplicative_order(2, 4)
        with self.assertRaises(ValueError):
            ntheory.discrete_log(1, 2, 0)


if __name__ == "__main__":
    unittest.main()
