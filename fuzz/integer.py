"""Comparative fuzzing of AlgebraicAL's integer layer against CPython's int.

Each case is one line of fuzz/integer_driver.cpp's format (see the comment at the top of that file). The operands are
random and adversarial: sizes on either side of the Karatsuba thresholds (32 limbs for products, 48 for squares), of
Toom-3's (128 and 160), of Toom-4's (400 and 480) and of division by halves (32), limbs of all ones and of zeros,
powers of two and their neighbours, divisors whose top limbs force the quotient correction of the long division,
dividends b · B^k − 1 whose every block's remainder nears the divisor, consecutive Fibonacci numbers for the GCD,
half-GCD and Schönhage–Strassen with their thresholds forced low, and every sign. Answers that have certificates are
also checked against them: Bézout's identity and bounds for gcdext, the root's bounds for isqrt and iroot.

CPython's int is the oracle and is always present. The campaign is a pure function of --seed. A disagreement prints
the seed, the case number and the operation line (one operation is already minimal), then exits with status 1:

    python3 fuzz/integer.py --driver build/fuzz/fuzz/integer_driver --seed S --iterations N
"""
import argparse
import math
import random
import subprocess
import sys

LIMB = 1 << 64
DIGITS = "0123456789abcdefghijklmnopqrstuvwxyz"


def hx(x):
    return format(x, "x") if x >= 0 else "-" + format(-x, "x")


def in_base(x, base):
    if x == 0:
        return "0"
    sign, x = ("-", -x) if x < 0 else ("", x)
    out = []
    while x:
        x, d = divmod(x, base)
        out.append(DIGITS[d])
    return sign + "".join(reversed(out))


# ---------------------------------------------------------------------------------------------------------------------
# Operands
# ---------------------------------------------------------------------------------------------------------------------

SIZES = [0, 1, 1, 2, 2, 3, 4, 5, 8, 16, 31, 32, 33, 47, 48, 49, 63, 64, 65, 97, 127, 128, 130, 159, 160, 200, 300, 399,
         400, 405, 479, 480, 600]


def limbs_value(rng, n):
    value = 0
    for _ in range(n):
        kind = rng.randrange(8)
        limb = 0 if kind == 0 else (LIMB - 1 if kind == 1 else rng.getrandbits(64))
        value = (value << 64) | limb
    return value


def natural(rng, max_size=None):
    kind = rng.randrange(10)
    if kind == 0:  # a power of two, or its neighbour
        p = rng.randrange(0, 64 * 70)
        return max(0, (1 << p) + rng.choice([-1, 0, 1]))
    if kind == 1:  # all ones
        return (1 << rng.randrange(1, 64 * 70)) - 1
    if kind == 2:
        return rng.getrandbits(rng.randrange(1, 130))
    n = rng.choice(SIZES)
    if max_size is not None:
        n = min(n, max_size)
    return limbs_value(rng, n)


def signed(rng, max_size=None):
    x = natural(rng, max_size)
    return -x if rng.randrange(2) else x


def nonzero(rng, max_size=None):
    x = signed(rng, max_size)
    return x if x != 0 else rng.choice([1, -1, 3, LIMB - 1])


def hard_divisor(rng):
    # Normalised tops (d1, d0) with lower limbs of all ones: the 3-by-2 estimate then overshoots for dividends near a
    # multiple of the divisor.
    n = rng.randrange(2, 8)
    top = (1 << 63) | rng.getrandbits(rng.randrange(1, 64))
    rest = [LIMB - 1] * (n - 2) + [rng.choice([0, LIMB - 1, rng.getrandbits(64)])]
    value = top
    for limb in rest:
        value = (value << 64) | limb
    return value


def fibonacci_pair(rng):
    n = rng.randrange(2, 3000)
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a, b


# ---------------------------------------------------------------------------------------------------------------------
# Cases: (line, expected answer or a checker)
# ---------------------------------------------------------------------------------------------------------------------

def euclid_parts(a, b):
    out = []
    q = abs(a) // abs(b) * (1 if (a < 0) == (b < 0) else -1)
    r = a - q * b
    out += [q, r]
    q, r = divmod(a, b)  # floor
    out += [q, r]
    q = -((-a) // b)  # ceiling
    out += [q, a - q * b]
    q = a // b if b > 0 else -((-a) // b)  # euclidean: remainder in [0, |b|)
    r = a - q * b
    if r < 0:
        q, r = (q - 1, r + b) if b > 0 else (q + 1, r - b)
    out += [q, r]
    return " ".join(hx(v) for v in out)


def iroot(n, k):
    if n < 0:
        return -iroot(-n, k)
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + k - 1) // k)
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            return x
        x = y


def make_case(rng):
    op = rng.choice(["add", "sub", "mul", "mul", "sqr", "div", "div", "div", "shl", "shr", "and", "or", "xor", "not",
                     "bits", "gcd", "gcd", "hgcd", "hgcd", "hgcdext", "hgcdext", "fft", "fft", "lcm", "gcdext", "gcdext", "inverse", "powmod", "pow", "isqrt", "iroot",
                     "square", "radix", "double", "fact", "binom"])
    if op in ("add", "sub", "mul", "and", "or", "xor"):
        a, b = signed(rng), signed(rng)
        f = {"add": a + b, "sub": a - b, "mul": a * b, "and": a & b, "or": a | b, "xor": a ^ b}[op]
        return f"{op} {hx(a)} {hx(b)}", hx(f)
    if op == "sqr":
        a = signed(rng)
        return f"sqr {hx(a)}", hx(a * a)
    if op == "div":
        kind = rng.randrange(4)
        if kind == 0:
            b = hard_divisor(rng) * rng.choice([1, -1])
            a = b * signed(rng, 4) + rng.choice([-1, 0, 1]) * rng.getrandbits(64)
        elif kind == 1:
            # b · B^k − 1: every block of the division by halves leaves a remainder of b − 1.
            b = natural(rng) | 1
            a = (b << (64 * rng.randrange(1, 400))) - 1
        else:
            a, b = signed(rng), nonzero(rng)
        if rng.randrange(20) == 0:
            return f"div {hx(a)} 0", "error: domain"
        return f"div {hx(a)} {hx(b)}", euclid_parts(a, b)
    if op == "shl":
        a, k = signed(rng, 33), rng.randrange(0, 700)
        return f"shl {hx(a)} {k}", hx(a << k)
    if op == "shr":
        a, k = signed(rng), rng.randrange(0, 9000)
        return f"shr {hx(a)} {k}", hx(a >> k)
    if op == "not":
        a = signed(rng)
        return f"not {hx(a)}", hx(~a)
    if op == "bits":
        a = signed(rng)
        tz = 0 if a == 0 else (a & -a).bit_length() - 1
        return f"bits {hx(a)}", f"{a.bit_length()} {bin(abs(a)).count('1')} {tz}"
    if op in ("gcd", "lcm"):
        if rng.randrange(4) == 0:
            a, b = fibonacci_pair(rng)
        else:
            c = signed(rng, 3)
            a, b = signed(rng, 33) * c, signed(rng, 33) * c
        f = math.gcd(a, b) if op == "gcd" else math.lcm(a, b)
        return f"{op} {hx(a)} {hx(b)}", hx(f)
    if op == "fft":
        # Schönhage–Strassen with its parameters forced low: every transform length on operands of a few limbs to a
        # few hundred, the pointwise products recursing.
        a, b = natural(rng), natural(rng)
        k, inner = rng.choice([0, 2, 3, 4, 5]), rng.choice([4, 16, 40, 1000000])
        return f"fft {hx(a)} {hx(b)} {k} {inner}", hx(a * b)
    if op == "hgcd":
        # Half-GCD with its thresholds forced low, so that operands of a few dozen limbs recurse deeply.
        if rng.randrange(4) == 0:
            a, b = fibonacci_pair(rng)
        else:
            c = natural(rng, 6)
            a, b = natural(rng, 120) * c, natural(rng, 120) * c
        top, base = rng.randrange(0, 4), rng.randrange(1, 8)
        return f"hgcd {hx(a)} {hx(b)} {top} {base}", hx(math.gcd(a, b))
    if op == "hgcdext":
        # The extended GCD by half-GCD, thresholds forced low; Euclid's coefficient exactly, from the plain algorithm.
        if rng.randrange(4) == 0:
            a, b = fibonacci_pair(rng)
        else:
            c = natural(rng, 6)
            a, b = natural(rng, 60) * c, natural(rng, 60) * c
        top, base = rng.randrange(0, 4), rng.randrange(1, 8)
        x, y, s0, s1 = abs(a), abs(b), 1, 0
        while y:
            q, r = divmod(x, y)
            x, y, s0, s1 = y, r, s1, s0 - q * s1
        return f"hgcdext {hx(a)} {hx(b)} {top} {base}", f"{hx(x)} {hx(s0)}"
    if op == "gcdext":
        a, b = (fibonacci_pair(rng) if rng.randrange(4) == 0 else (signed(rng, 33), signed(rng, 33)))
        return f"gcdext {hx(a)} {hx(b)}", ("bezout", a, b)
    if op == "inverse":
        a, m = signed(rng, 8), natural(rng, 8)
        if m <= 0:
            return f"inverse {hx(a)} {hx(m)}", "error: domain"
        try:
            expected = hx(pow(a, -1, m))
        except ValueError:
            expected = "none"
        return f"inverse {hx(a)} {hx(m)}", expected
    if op == "powmod":
        a, e, m = signed(rng, 8), signed(rng, 2), natural(rng, 8)
        if rng.randrange(3) == 0:  # every window width, odd moduli about Montgomery's 28 limbs
            e, m = natural(rng, 12), limbs_value(rng, rng.choice([1, 2, 4, 27, 28, 29, 32])) | 1
        if m <= 0:
            return f"powmod {hx(a)} {hx(e)} {hx(m)}", "error: domain"
        try:
            expected = hx(pow(a, e, m))
        except ValueError:
            expected = "error: domain"
        return f"powmod {hx(a)} {hx(e)} {hx(m)}", expected
    if op == "pow":
        a = signed(rng, 4)
        e = rng.randrange(0, 40) if abs(a) > 1 else rng.randrange(0, 1 << 40)
        return f"pow {hx(a)} {e}", hx(a ** e)
    if op == "isqrt":
        a = natural(rng)
        if rng.randrange(3) == 0:
            a = a * a + rng.choice([-1, 0, 1]) if a else 0
            a = max(a, 0)
        if rng.randrange(20) == 0:
            return f"isqrt -{hx(a + 1)}", "error: domain"
        r = math.isqrt(a)
        return f"isqrt {hx(a)}", f"{hx(r)} {hx(a - r * r)}"
    if op == "iroot":
        k = rng.randrange(1, 12)
        a = signed(rng, 20)
        if a < 0 and k % 2 == 0:
            return f"iroot {hx(a)} {k}", "error: domain"
        return f"iroot {hx(a)} {k}", hx(iroot(a, k))
    if op == "square":
        a = signed(rng, 20)
        if rng.randrange(2):
            a = a * a
        return f"square {hx(a)}", "1" if a >= 0 and math.isqrt(a) ** 2 == a else "0"
    if op == "radix":
        a, base = signed(rng, rng.choice([20, None])), rng.randrange(2, 37)
        return f"radix {hx(a)} {base}", f"{in_base(a, base)} {hx(a)}"
    if op == "double":
        a = signed(rng, 20)
        try:
            expected = float(a)
        except OverflowError:
            expected = math.inf if a > 0 else -math.inf
        return f"double {hx(a)}", ("double", expected)
    if op == "fact":
        n = rng.randrange(0, 600)
        return f"fact {n}", hx(math.factorial(n))
    n = rng.randrange(0, 400)
    k = rng.randrange(0, n + 3)
    return f"binom {n} {k}", hx(math.comb(n, k))


def check(expected, got):
    if isinstance(expected, str):
        return got == expected
    if expected[0] == "double":
        try:
            return float.fromhex(got) == expected[1]
        except ValueError:
            return False
    _, a, b = expected
    try:
        g, s, t = (int(v, 16) for v in got.split())
    except ValueError:
        return False
    if g != math.gcd(a, b) or s * a + t * b != g:
        return False
    if a == 0 or b == 0:
        return True
    return abs(s) <= abs(b) // g and abs(t) <= abs(a) // g


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--driver", required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--batch", type=int, default=500)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    done = 0
    while done < args.iterations:
        cases = [make_case(rng) for _ in range(min(args.batch, args.iterations - done))]
        text = "".join(line + "\n" for line, _ in cases)
        try:
            run = subprocess.run([args.driver], input=text, capture_output=True, text=True, timeout=600)
        except subprocess.TimeoutExpired:
            print(f"fuzz/integer.py: the driver timed out (seed {args.seed}, cases {done}..{done + len(cases)})")
            return 1
        answers = run.stdout.splitlines()
        if run.returncode != 0 or len(answers) != len(cases):
            print(f"fuzz/integer.py: the driver failed (status {run.returncode}, seed {args.seed}, cases from {done})")
            print(run.stderr[-2000:])
            return 1
        for k, ((line, expected), got) in enumerate(zip(cases, answers)):
            if not check(expected, got):
                print(f"fuzz/integer.py: DISAGREEMENT (seed {args.seed}, case {done + k})")
                print(f"  case:     {line[:4000]}")
                print(f"  expected: {str(expected)[:4000]}")
                print(f"  got:      {got[:4000]}")
                return 1
        done += len(cases)
    print(f"fuzz/integer.py: {done} cases agree with CPython (seed {args.seed})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
