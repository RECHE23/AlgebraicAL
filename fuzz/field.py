"""Comparative fuzzing of AlgebraicAL's finite fields, gf<P> and gfq<P, K>, against a reference written here.

Each case is one line of fuzz/field_driver.cpp's format (see the comment at the top of that file). The reference is
arithmetic in GF(p)[x] / (f) on Python's integers: schoolbook products reduced by f, the inverse as x^(q − 2), the
trace and the norm from their definitions (the sum and the product of the conjugates x^(p^i)). Its default modulus is
found independently of the library's Rabin test: the least monic f of degree k (its lower coefficients read as the
digits of a number in base p, the constant first) with no monic factor of degree at most k/2, found by trial division
for small p, and for degree 2 or 3 by the absence of a root (Euler's criterion for degree 2). The operands are
random and adversarial: zero, one, the generator, -1, coefficients near p, integers of any sign and size.

The campaign is a pure function of --seed. A disagreement prints the seed, the case number and the operation line,
then exits with status 1:

    python3 fuzz/field.py --driver build/fuzz/fuzz/field_driver --seed S --iterations N
"""
import argparse
import itertools
import random
import subprocess
import sys

M61 = 2**61 - 1
P64 = 2**64 - 59
FIELDS = {  # name: (p, k), k = 0 for GF(p) itself
    "gf2": (2, 0),
    "gf65537": (65537, 0),
    "gfm61": (M61, 0),
    "gfp64": (P64, 0),
    "gfq2_8": (2, 8),
    "gfq3_5": (3, 5),
    "gfq7_3": (7, 3),
    "gfq65537_2": (65537, 2),
    "gfqm61_2": (M61, 2),
    "gfqp64_2": (P64, 2),
}


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_mod(a, b, p):
    """The remainder of a by the monic b over GF(p)."""
    a = trim(c % p for c in a)
    while len(a) >= len(b):
        c, shift = a[-1], len(a) - len(b)
        for i, bi in enumerate(b):
            a[shift + i] = (a[shift + i] - c * bi) % p
        a = trim(a)
    return a


def has_root(f, p):
    """Whether the monic f (coefficients constant first, leading 1 included) has a root in GF(p)."""
    if len(f) == 3:  # x^2 + b x + c: a root iff the discriminant is a square
        d = (f[1] * f[1] - 4 * f[0]) % p
        return p == 2 and (f[0] == 0 or (f[0] + f[1] + 1) % 2 == 0) or p != 2 and (d == 0 or pow(d, (p - 1) // 2, p) == 1)
    return any(sum(c * pow(x, i, p) for i, c in enumerate(f)) % p == 0 for x in range(p))


def irreducible(f, p):
    k = len(f) - 1
    if k <= 3:
        return k == 1 or not has_root(f, p)
    for d in range(1, k // 2 + 1):  # trial division by every monic g of degree d (small p only)
        for lower in itertools.product(range(p), repeat=d):
            if not poly_mod(f, list(lower) + [1], p):
                return False
    return True


def least_irreducible(p, k):
    for number in itertools.count(0 if k == 1 else 1):
        lower = []
        for _ in range(k):
            number, digit = divmod(number, p)
            lower.append(digit)
        if number == 0 and irreducible(lower + [1], p):
            return lower


class Field:
    def __init__(self, p, k):
        self.p, self.k = p, k
        self.f = least_irreducible(p, k) + [1] if k else None
        self.q = p ** max(k, 1)

    def reduce(self, a):
        if not self.k:
            return [a[0] % self.p] if a else [0]
        r = poly_mod(a, self.f, self.p)
        return r + [0] * (self.k - len(r))

    def mul(self, a, b):
        if not self.k:
            return [a[0] * b[0] % self.p]
        product = [0] * (2 * self.k)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                product[i + j] += x * y
        return self.reduce(product)

    def pow(self, a, e):
        if e < 0:
            a, e = self.inverse(a), -e
        out = self.reduce([1])
        while e:
            if e & 1:
                out = self.mul(out, a)
            a, e = self.mul(a, a), e >> 1
        return out

    def is_zero(self, a):
        return not any(a)

    def inverse(self, a):
        if self.is_zero(a):
            raise ZeroDivisionError
        return self.pow(a, self.q - 2)

    def text(self, a):
        return ",".join(str(c) for c in a)


def element(rng, field):
    width = max(field.k, 1)
    kind = rng.randrange(8)
    if kind == 0:
        return [0] * width
    if kind == 1:
        return field.reduce([1])
    if kind == 2 and field.k:
        return field.reduce([0, 1])
    if kind == 3:
        return field.reduce([-1])
    if kind == 4:
        return [field.p - 1 - rng.randrange(min(field.p, 3)) for _ in range(width)]
    return [rng.randrange(field.p) for _ in range(width)]


def make_case(rng, fields):
    name = rng.choice(list(FIELDS))
    field = fields[name]
    ops = ["add", "sub", "mul", "div", "neg", "inv", "pow", "int"] + (["frob", "trace", "norm", "modulus"] if field.k else [])
    op = rng.choice(ops)
    x, y = element(rng, field), element(rng, field)
    p = field.p
    if op == "modulus":
        return f"{name} modulus", field.text(field.f[:-1])
    if op == "int":
        n = rng.getrandbits(rng.choice([1, 8, 64, 130, 300])) * rng.choice([1, -1])
        return f"{name} int {n}", field.text(field.reduce([n]))
    line = f"{name} {op} {field.text(x)}"
    if op == "neg":
        return line, field.text([(-c) % p for c in x])
    if op == "inv":
        return line, "error: zero" if field.is_zero(x) else field.text(field.inverse(x))
    if op == "pow":
        e = rng.choice([0, 1, 2, -1, -2, field.q - 1, field.q, rng.getrandbits(rng.choice([8, 64, 200]))]) * rng.choice([1, -1])
        expected = "error: zero" if e < 0 and field.is_zero(x) else field.text(field.pow(x, e))
        return f"{line} {e}", expected
    if op == "frob":
        return line, field.text(field.pow(x, p))
    if op in ("trace", "norm"):
        conjugates = [field.pow(x, p**i) for i in range(field.k)]
        if op == "trace":
            total = [sum(c) % p for c in zip(*conjugates)]
        else:
            total = field.reduce([1])
            for c in conjugates:
                total = field.mul(total, c)
        if any(total[1:]):
            raise AssertionError(f"the reference's {op} left GF(p): {total}")
        return line, str(total[0])
    line += f" {field.text(y)}"
    if op == "add":
        return line, field.text([(a + b) % p for a, b in zip(x, y)])
    if op == "sub":
        return line, field.text([(a - b) % p for a, b in zip(x, y)])
    if op == "mul":
        return line, field.text(field.mul(x, y))
    return line, "error: zero" if field.is_zero(y) else field.text(field.mul(x, field.inverse(y)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--driver", required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--batch", type=int, default=500)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    fields = {name: Field(p, k) for name, (p, k) in FIELDS.items()}
    done = 0
    while done < args.iterations:
        cases = [make_case(rng, fields) for _ in range(min(args.batch, args.iterations - done))]
        lines = "".join(line + "\n" for line, _ in cases)
        try:
            run = subprocess.run([args.driver], input=lines, capture_output=True, text=True, timeout=600)
        except subprocess.TimeoutExpired:
            print(f"fuzz/field.py: the driver timed out (seed {args.seed}, cases {done}..{done + len(cases)})")
            return 1
        answers = run.stdout.splitlines()
        if run.returncode != 0 or len(answers) != len(cases):
            print(f"fuzz/field.py: the driver failed (status {run.returncode}, seed {args.seed}, cases from {done})")
            print(run.stderr[-2000:])
            return 1
        for k, ((line, expected), got) in enumerate(zip(cases, answers)):
            if got != expected:
                print(f"fuzz/field.py: DISAGREEMENT (seed {args.seed}, case {done + k})")
                print(f"  case:     {line[:4000]}")
                print(f"  expected: {expected[:4000]}")
                print(f"  got:      {got[:4000]}")
                return 1
        done += len(cases)
    print(f"fuzz/field.py: {done} cases agree with the reference (seed {args.seed})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
