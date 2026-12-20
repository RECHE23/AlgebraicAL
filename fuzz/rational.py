"""Comparative fuzzing of AlgebraicAL's rational layer against CPython's fractions.Fraction.

Each case is one line of fuzz/rational_driver.cpp's format (see the comment at the top of that file). The operands are
random and adversarial: small and huge terms, shared and coprime denominators (Henrici's paths), integers, zero,
values on the ties of every rounding, doubles of every kind (subnormal, near the overflow, ties between two doubles),
decimal notation with and without point and exponent. The continued fraction and the simplest rational have
references written here from their definitions.

CPython is the oracle and is always present. The campaign is a pure function of --seed. A disagreement prints the
seed, the case number and the operation line, then exits with status 1:

    python3 fuzz/rational.py --driver build/fuzz/fuzz/rational_driver --seed S --iterations N
"""
import argparse
import math
import random
import struct
import subprocess
import sys
from fractions import Fraction

DIGITS = "0123456789abcdefghijklmnopqrstuvwxyz"


def text(x):
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def in_base(n, base):
    if n == 0:
        return "0"
    sign, n = ("-", -n) if n < 0 else ("", n)
    out = []
    while n:
        n, d = divmod(n, base)
        out.append(DIGITS[d])
    return sign + "".join(reversed(out))


def integer(rng, bits=None):
    bits = bits if bits is not None else rng.choice([0, 1, 3, 8, 31, 64, 65, 127, 200, 700, 3000])
    value = rng.getrandbits(bits) if bits else rng.randrange(0, 3)
    return value if rng.randrange(2) else -value


def positive(rng, bits=None):
    return abs(integer(rng, bits)) + 1


def fraction(rng):
    kind = rng.randrange(6)
    if kind == 0:
        return Fraction(integer(rng))
    if kind == 1:  # a dyadic or decimal denominator, the kind the conversions meet
        return Fraction(integer(rng), rng.choice([2, 10]) ** rng.randrange(0, 80))
    return Fraction(integer(rng), positive(rng))


def pair(rng):
    a = fraction(rng)
    if rng.randrange(3) == 0:  # a shared denominator factor
        g = positive(rng, 40)
        a = Fraction(integer(rng), positive(rng, 30) * g)
        return a, Fraction(integer(rng), positive(rng, 30) * g)
    return a, fraction(rng)


def random_double(rng):
    kind = rng.randrange(4)
    if kind == 0:
        bits = rng.getrandbits(52)  # subnormal
    elif kind == 1:
        bits = (rng.choice([1, 2, 2045, 2046]) << 52) | rng.getrandbits(52)
    else:
        bits = rng.getrandbits(63) & ~(0x7FF << 52) | (rng.randrange(1, 2047) << 52)
    bits |= rng.randrange(2) << 63
    return struct.unpack("<d", struct.pack("<Q", bits))[0]


def near_double(rng):
    # A tie between two neighbouring doubles, or just beside it, possibly in the subnormals or above the largest.
    x = abs(random_double(rng))
    if rng.randrange(8) == 0:
        x = sys.float_info.max
    up = math.nextafter(x, math.inf)
    if math.isinf(up):
        up_value = Fraction(2) ** 1024
    else:
        up_value = Fraction(up)
    mid = (Fraction(x) + up_value) / 2
    nudge = rng.choice([0, 0, Fraction(1, 2**2000), -Fraction(1, 2**2000)])
    return (mid + nudge) * rng.choice([1, -1])


def to_float(x):
    try:
        return float(x)
    except OverflowError:
        return math.inf if x > 0 else -math.inf


def simplest(low, high):
    if low <= 0 <= high:
        return Fraction(0)
    if high < 0:
        return -simplest(-high, -low)
    whole = math.floor(low)
    if whole == low:
        return Fraction(whole)
    if whole + 1 <= high:
        return Fraction(whole + 1)
    return whole + 1 / simplest(1 / (high - whole), 1 / (low - whole))


def decimal_text(rng):
    sign = rng.choice(["", "-", "+"])
    whole = "".join(rng.choice("0123456789") for _ in range(rng.randrange(0, 30)))
    after = "".join(rng.choice("0123456789") for _ in range(rng.randrange(0, 30)))
    point = rng.choice([".", ""]) if whole and after else "."
    if not whole and not after:
        whole = "7"
    body = whole + point + after if point else whole + after
    if rng.randrange(2):
        body += rng.choice("eE") + rng.choice(["", "-", "+"]) + str(rng.randrange(0, 400))
    return sign + body


def make_case(rng):
    op = rng.choice(["add", "sub", "mul", "div", "cmp", "pow", "round", "double", "double", "fromdouble", "parse",
                     "radix", "cf", "limit", "simplest"])
    if op in ("add", "sub", "mul", "div", "cmp"):
        a, b = pair(rng)
        if op == "cmp" and rng.randrange(4) == 0:
            b = a
        if op == "div" and b == 0:
            return f"div {text(a)} {text(b)}", "error: domain"
        result = {"add": lambda: a + b, "sub": lambda: a - b, "mul": lambda: a * b, "div": lambda: a / b}
        if op == "cmp":
            return f"cmp {text(a)} {text(b)}", str((a > b) - (a < b))
        return f"{op} {text(a)} {text(b)}", text(result[op]())
    if op == "pow":
        a, k = Fraction(integer(rng, 40), positive(rng, 40)), rng.randrange(-12, 13)
        if a == 0 and k < 0:
            return f"pow {text(a)} {k}", "error: domain"
        return f"pow {text(a)} {k}", text(a**k)
    if op == "round":
        a = fraction(rng) if rng.randrange(2) else Fraction(2 * integer(rng, 50) + 1, 2)
        return f"round {text(a)}", f"{math.floor(a)} {math.ceil(a)} {math.trunc(a)} {round(a)}"
    if op == "double":
        a = fraction(rng) if rng.randrange(2) else near_double(rng)
        if rng.randrange(6) == 0:
            a = Fraction(integer(rng, 1100), positive(rng, 40)) * rng.choice([1, Fraction(1, 2**2100)])
        return f"double {text(a)}", ("double", to_float(a))
    if op == "fromdouble":
        x = random_double(rng)
        return f"fromdouble {x.hex()}", text(Fraction(x))
    if op == "parse":
        t = decimal_text(rng)
        return f"parse {t}", text(Fraction(t))
    if op == "radix":
        a, base = fraction(rng), rng.randrange(2, 37)
        written = in_base(a.numerator, base) + ("" if a.denominator == 1 else "/" + in_base(a.denominator, base))
        return f"radix {text(a)} {base}", f"{written} {text(a)}"
    if op == "cf":
        a = fraction(rng)
        p, q, terms = a.numerator, a.denominator, []
        while q:
            terms.append(p // q)
            p, q = q, p % q
        return f"cf {text(a)}", " ".join(str(t) for t in terms) + " " + text(a)
    if op == "limit":
        a, n = fraction(rng), positive(rng, rng.choice([3, 10, 40, 100]))
        return f"limit {text(a)} {n}", text(a.limit_denominator(n))
    a, b = sorted(pair(rng))
    if rng.randrange(4) == 0:
        b = a + Fraction(1, positive(rng, 20))
    return f"simplest {text(a)} {text(b)}", text(simplest(a, b))


def check(expected, got):
    if isinstance(expected, str):
        return got == expected
    try:
        return float.fromhex(got) == expected[1]
    except ValueError:
        return False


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
        lines = "".join(line + "\n" for line, _ in cases)
        try:
            run = subprocess.run([args.driver], input=lines, capture_output=True, text=True, timeout=600)
        except subprocess.TimeoutExpired:
            print(f"fuzz/rational.py: the driver timed out (seed {args.seed}, cases {done}..{done + len(cases)})")
            return 1
        answers = run.stdout.splitlines()
        if run.returncode != 0 or len(answers) != len(cases):
            print(f"fuzz/rational.py: the driver failed (status {run.returncode}, seed {args.seed}, cases from {done})")
            print(run.stderr[-2000:])
            return 1
        for k, ((line, expected), got) in enumerate(zip(cases, answers)):
            if not check(expected, got):
                print(f"fuzz/rational.py: DISAGREEMENT (seed {args.seed}, case {done + k})")
                print(f"  case:     {line[:4000]}")
                print(f"  expected: {str(expected)[:4000]}")
                print(f"  got:      {got[:4000]}")
                return 1
        done += len(cases)
    print(f"fuzz/rational.py: {done} cases agree with CPython (seed {args.seed})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
