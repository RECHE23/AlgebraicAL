"""Comparative fuzzing of AlgebraicAL's number-theory layer against SymPy.

Each case is one line of fuzz/ntheory_driver.cpp's format (see the comment at the top of that file). The operands are
random and adversarial: primes and composites from one bit to a few hundred, products of chosen primes (many just
above the trial-division bound of 1000, repeated factors, squares and higher powers), Carmichael numbers and strong
pseudoprimes, moduli with a deep 2-adic order for the square roots, and systems of congruences with shared factors.
Factorisations are kept within quick reach (every prime factor but the largest below 2^48): Pollard's rho on one
limb, the elliptic-curve method past it, on products of two or three primes of 33 to 48 bits among others.

SymPy is the oracle; without it the campaign says so and skips. The campaign is a pure function of --seed. A
disagreement prints the seed, the case number and the operation line, then exits with status 1:

    python3 fuzz/ntheory.py --driver build/fuzz/fuzz/ntheory_driver --seed S --iterations N
"""
import argparse
import math
import random
import subprocess
import sys

try:
    import sympy
    from sympy.functions.combinatorial.numbers import jacobi_symbol, mobius, totient
    from sympy.ntheory import factorint, isprime, nextprime, perfect_power, prevprime, primerange, sqrt_mod
    from sympy.ntheory.modular import solve_congruence
except ImportError:  # pragma: no cover
    sympy = None

# Products of primes below 1000 that pass Fermat or Miller–Rabin to some bases: Carmichael numbers and strong
# pseudoprimes, on one limb and above.
TRAPS = [561, 1105, 1729, 2465, 2821, 6601, 8911, 2047, 3277, 4033, 4681, 25326001, 3215031751, 2152302898747,
         3474749660383, 341550071728321, 3825123056546413051, 318665857834031151167461,
         3317044064679887385961981, 18446744073709551617, 2**128 + 1]


def prime(rng, bits):
    return sympy.randprime(1 << (bits - 1), 1 << bits) if bits > 1 else 2


def composite(rng):
    kind = rng.randrange(5)
    if kind == 4:  # two or three primes of 33 to 48 bits, past one limb: the elliptic-curve method's
        return math.prod(prime(rng, rng.randrange(33, 49)) for _ in range(rng.randrange(2, 4)))
    if kind == 0:  # many primes just above 1000
        return math.prod(nextprime(1000 + rng.randrange(2000)) for _ in range(rng.randrange(2, 9)))
    if kind == 1:  # powers and repeats
        return math.prod(prime(rng, rng.randrange(2, 34)) ** rng.randrange(1, 5) for _ in range(rng.randrange(1, 4)))
    # small factors times one large prime
    small = math.prod(prime(rng, rng.randrange(2, 41)) for _ in range(rng.randrange(0, 4)))
    return small * prime(rng, rng.choice([2, 20, 64, 65, 100, 200]))


def candidate(rng):
    kind = rng.randrange(6)
    if kind == 0:
        return prime(rng, rng.choice([2, 10, 20, 32, 63, 64, 65, 66, 100, 128, 200, 300]))
    if kind == 1:
        return composite(rng)
    if kind == 2:
        return rng.choice(TRAPS)
    if kind == 3:
        p = prime(rng, rng.choice([20, 33, 64, 70]))
        return p * p
    return rng.getrandbits(rng.choice([2, 8, 20, 40, 63, 64, 65, 80, 128, 256])) | 1


def smallest_root(a, p):
    roots = sqrt_mod(a, p, all_roots=True)
    return str(min(roots)) if roots else "none"


def make_case(rng):
    op = rng.choice(["isprime", "isprime", "isprime", "next", "prev", "jacobi", "kronecker", "factor", "factor",
                     "power", "totient", "moebius", "divisors", "sqrtmod", "sqrtmod", "crt", "sieve"])
    if op == "isprime":
        n = candidate(rng) * rng.choice([1, 1, 1, -1])
        return f"isprime {n}", "1" if isprime(n) else "0"
    if op == "next":
        n = rng.getrandbits(rng.choice([1, 10, 40, 64, 100, 200])) * rng.choice([1, -1])
        return f"next {n}", str(nextprime(n))
    if op == "prev":
        n = rng.getrandbits(rng.choice([2, 10, 40, 64, 100, 200]))
        return f"prev {n}", str(prevprime(n)) if n > 2 else "error: domain"
    if op in ("jacobi", "kronecker"):
        a = rng.getrandbits(rng.choice([4, 64, 200])) * rng.choice([1, -1])
        n = rng.getrandbits(rng.choice([4, 64, 200])) * rng.choice([1, -1])
        if op == "jacobi":
            n = abs(n) | 1
            return f"jacobi {a} {n}", str(jacobi_symbol(a, n))
        return f"kronecker {a} {n}", str(sympy.kronecker_symbol(a, n))
    if op == "factor":
        n = composite(rng) if rng.randrange(3) else rng.getrandbits(rng.choice([1, 20, 48, 64])) + 1
        f = factorint(n)
        return f"factor {n}", " ".join(f"{p} {e}" for p, e in sorted(f.items())) or "1"
    if op == "power":
        n = rng.randrange(2, 1 << rng.choice([4, 64, 200])) ** rng.choice([1, 1, 2, 3, 5, 6, 12, 64])
        if n < 2:
            return f"power {n}", "error: domain"
        pp = perfect_power(n)
        return f"power {n}", f"{pp[0]} {pp[1]}" if pp else f"{n} 1"
    if op in ("totient", "moebius", "divisors"):
        n = composite(rng) if rng.randrange(2) else rng.randrange(1, 1 << 40)
        if op == "divisors":
            n = rng.randrange(1, 1 << 32) if rng.randrange(2) else math.prod(
                nextprime(rng.randrange(2, 3000)) ** rng.randrange(1, 3) for _ in range(rng.randrange(1, 4)))
            return f"divisors {n}", " ".join(str(d) for d in sympy.divisors(n))
        return f"{op} {n}", str(totient(n) if op == "totient" else mobius(n))
    if op == "sqrtmod":
        p = rng.choice([prime(rng, rng.choice([2, 8, 31, 64, 65, 127])), 998244353, 2013265921, 18446744069414584321,
                        3 * 2**30 + 1])
        a = rng.getrandbits(p.bit_length() + 4) * rng.choice([1, -1])
        if rng.randrange(2):
            a = a * a
        return f"sqrtmod {a} {p}", smallest_root(a % p, p)
    if op == "crt":
        count = rng.randrange(0, 5)
        pairs = []
        for _ in range(count):
            m = rng.choice([rng.randrange(1, 40), rng.getrandbits(64) + 1, prime(rng, 40)])
            pairs.append((rng.randrange(-100, 10**20), m))
        if pairs and rng.randrange(2):  # a consistent system with shared factors
            x = rng.getrandbits(80)
            pairs = [(x + m * rng.randrange(-5, 5), m * rng.choice([1, 2, 6])) for _, m in pairs]
        line = "crt " + " ".join(f"{r} {m}" for r, m in pairs)
        if not pairs:
            return line, "0 1"
        solved = solve_congruence(*pairs)
        return line, f"{solved[0]} {solved[1]}" if solved else "none"
    n = rng.randrange(0, 200000)
    primes = list(primerange(2, n + 1))
    return f"sieve {n}", f"{len(primes)} {sum(primes)}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--driver", required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--batch", type=int, default=200)
    args = parser.parse_args()
    if sympy is None:
        print("fuzz/ntheory.py: SymPy is missing (pip install sympy into .venv): skipped")
        return 0
    rng = random.Random(args.seed)
    random.seed(args.seed)  # sympy.randprime draws from the random module's own generator
    done = 0
    while done < args.iterations:
        cases = [make_case(rng) for _ in range(min(args.batch, args.iterations - done))]
        lines = "".join(line + "\n" for line, _ in cases)
        try:
            run = subprocess.run([args.driver], input=lines, capture_output=True, text=True, timeout=900)
        except subprocess.TimeoutExpired:
            print(f"fuzz/ntheory.py: the driver timed out (seed {args.seed}, cases {done}..{done + len(cases)})")
            return 1
        answers = run.stdout.splitlines()
        if run.returncode != 0 or len(answers) != len(cases):
            print(f"fuzz/ntheory.py: the driver failed (status {run.returncode}, seed {args.seed}, cases from {done})")
            print(run.stderr[-2000:])
            return 1
        for k, ((line, expected), got) in enumerate(zip(cases, answers)):
            if got != expected:
                print(f"fuzz/ntheory.py: DISAGREEMENT (seed {args.seed}, case {done + k})")
                print(f"  case:     {line[:4000]}")
                print(f"  expected: {expected[:4000]}")
                print(f"  got:      {got[:4000]}")
                return 1
        done += len(cases)
    print(f"fuzz/ntheory.py: {done} cases agree with SymPy (seed {args.seed})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
