"""Comparative fuzzing of AlgebraicAL's matrix layer against SymPy and references written here.

Each case is one line of fuzz/matrix_driver.cpp's format (see the comment at the top of that file). The rings are the
integers, the rationals, prime fields (2, 3, small primes, 2^61 − 1, 2^64 − 59, a prime past one limb) and the
residues modulo composites. The matrices are random and adversarial: shapes up to 9 × 9 (empty ones among them),
entries from 0 to 200 bits, low ranks (products of thin random factors), zero columns and rows, rows repeated, and
square systems that are singular only modulo the prime.

SymPy's DomainMatrix is the oracle over Z, Q and GF(p): determinants, ranks, reduced row echelon forms and their
pivots, inverses and solutions; the kernel's basis is read from SymPy's reduced form (1 at each free column, minus
the form's entries at the pivots), the one basis with that shape. Over a composite modulus, the ring operators are
images of the integers' (computed here), and elimination has a reference written here that takes the first nonzero
entry of a column as its pivot and fails exactly where the library must, on a pivot that is not a unit. Without SymPy
the campaign says so and skips. The campaign is a pure function of --seed. A disagreement prints the seed, the case
number and the operation line, then exits with status 1:

    python3 fuzz/matrix.py --driver build/fuzz/fuzz/matrix_driver --seed S --iterations N
"""
import argparse
import math
import random
import subprocess
import sys
from fractions import Fraction

try:
    import sympy
    from sympy import GF, QQ, ZZ
    from sympy.polys.matrices import DomainMatrix
except ImportError:  # pragma: no cover
    sympy = None

PRIMES = [2, 3, 5, 7, 101, 65537, 2**61 - 1, 2**64 - 59, 2**89 - 1]
COMPOSITES = [4, 6, 12, 30, 64, 2**64, 1000003 * 1000033]
ERROR = "error: domain"
SHAPE = "error: argument"


class Ring:
    """Z, Q or the residues modulo n: reduction, text, and SymPy's domain."""

    def __init__(self, kind, modulus=None):
        self.kind, self.modulus = kind, modulus

    def name(self):
        return {"Z": "Z", "Q": "Q"}.get(self.kind, str(self.modulus))

    def reduce(self, c):
        return c % self.modulus if self.kind == "mod" else c

    def text(self, c):
        if self.kind == "Q":
            c = Fraction(c)
            return str(c.numerator) if c.denominator == 1 else f"{c.numerator}/{c.denominator}"
        return str(self.reduce(c))

    def is_field(self):
        return self.kind == "Q" or (self.kind == "mod" and sympy.isprime(self.modulus))

    def domain(self):
        return {"Z": ZZ, "Q": QQ}.get(self.kind) or GF(self.modulus)

    def dm(self, a):
        k = self.domain()
        rows, columns, entries = a
        data = [[k(entries[i * columns + j]) if self.kind != "Q" else k(entries[i * columns + j].numerator,
                                                                          entries[i * columns + j].denominator)
                 for j in range(columns)] for i in range(rows)]
        return DomainMatrix(data, (rows, columns), k)

    def from_dm(self, m):
        rows, columns = m.shape
        out = []
        for row in m.to_list():
            for c in row:
                if self.kind == "Q":
                    out.append(Fraction(int(c.numerator), int(c.denominator)))
                elif self.kind == "mod":
                    out.append(int(c) % self.modulus)
                else:
                    out.append(int(c))
        return (rows, columns, out)

    def scalar(self, c):
        if self.kind == "Q":
            return Fraction(int(c.numerator), int(c.denominator))
        if self.kind == "mod":
            return int(c) % self.modulus
        return int(c)


def write(ring, a):
    rows, columns, entries = a
    return f"{rows}x{columns}:" + ",".join(ring.text(c) for c in entries)


def entry(rng, ring, bits):
    if ring.kind == "Q" and rng.random() < 0.5:
        return Fraction(rng.randint(-(2**bits), 2**bits), rng.randint(1, 2 ** max(bits // 2, 1)))
    c = rng.randint(-(2**bits), 2**bits)
    return Fraction(c) if ring.kind == "Q" else ring.reduce(c)


def random_matrix(rng, ring, rows, columns):
    bits = rng.choice([1, 2, 4, 8, 30, 64, 70, 200])
    if rng.random() < 0.4 and rows and columns:
        inner = rng.randint(0, min(rows, columns))
        left = [entry(rng, ring, 3) for _ in range(rows * inner)]
        right = [entry(rng, ring, bits) for _ in range(inner * columns)]
        entries = [ring.reduce(sum((left[i * inner + t] * right[t * columns + j] for t in range(inner)),
                                   Fraction(0) if ring.kind == "Q" else 0))
                   for i in range(rows) for j in range(columns)]
    else:
        entries = [entry(rng, ring, bits) for _ in range(rows * columns)]
    if rows and columns and rng.random() < 0.2:
        j = rng.randrange(columns)
        for i in range(rows):
            entries[i * columns + j] = 0
    if rows > 1 and rng.random() < 0.15:
        i, k = rng.sample(range(rows), 2)
        entries[k * columns:(k + 1) * columns] = entries[i * columns:(i + 1) * columns]
    return (rows, columns, entries)


def entrywise(ring, a, b, op):
    if a[:2] != b[:2]:
        return SHAPE
    return write(ring, (a[0], a[1], [ring.reduce(op(x, y)) for x, y in zip(a[2], b[2])]))


def product(ring, a, b):
    if a[1] != b[0]:
        return SHAPE
    m, k, n = a[0], a[1], b[1]
    zero = Fraction(0) if ring.kind == "Q" else 0
    return write(ring, (m, n, [ring.reduce(sum((a[2][i * k + t] * b[2][t * n + j] for t in range(k)), zero))
                               for i in range(m) for j in range(n)]))


# ---- elimination modulo a composite, the library's pivot rule: the first nonzero entry at or below the row


class NotUnit(Exception):
    pass


def unit_inverse(c, n):
    if math.gcd(c, n) != 1:
        raise NotUnit
    return pow(c, -1, n)


def rref_mod(n, a):
    rows, columns, entries = a
    m = [list(entries[i * columns:(i + 1) * columns]) for i in range(rows)]
    pivots, r = [], 0
    for c in range(columns):
        if r == rows:
            break
        p = next((i for i in range(r, rows) if m[i][c] % n), None)
        if p is None:
            continue
        m[p], m[r] = m[r], m[p]
        inv = unit_inverse(m[r][c], n)
        m[r] = [x * inv % n for x in m[r]]
        for i in range(rows):
            if i != r and m[i][c]:
                f = m[i][c]
                m[i] = [(x - f * y) % n for x, y in zip(m[i], m[r])]
        pivots.append(c)
        r += 1
    return (rows, columns, [x for row in m for x in row]), pivots


def det_mod(n, a):
    size = a[0]
    m = [list(a[2][i * size:(i + 1) * size]) for i in range(size)]
    out = 1
    for c in range(size):
        p = next((i for i in range(c, size) if m[i][c] % n), None)
        if p is None:
            return 0
        if p != c:
            m[p], m[c] = m[c], m[p]
            out = -out
        out = out * m[c][c] % n
        inv = unit_inverse(m[c][c], n)
        for i in range(c + 1, size):
            f = m[i][c] * inv % n
            m[i] = [(x - f * y) % n for x, y in zip(m[i], m[c])]
    return out % n


# ---- the field operations from a reduced form


def zero_of(ring):
    return Fraction(0) if ring.kind == "Q" else 0


def one_of(ring):
    return Fraction(1) if ring.kind == "Q" else ring.reduce(1)


def reduced_form(ring, a):
    if ring.kind == "mod" and not ring.is_field():
        return rref_mod(ring.modulus, a)
    if a[0] == 0 or a[1] == 0:
        return (a[0], a[1], [zero_of(ring)] * (a[0] * a[1])), []
    form, pivots = ring.dm(a).rref()
    return ring.from_dm(form), list(pivots)


def kernel_of(ring, a, form, pivots):
    rows, columns = a[0], a[1]
    free = [c for c in range(columns) if c not in pivots]
    out = [zero_of(ring)] * (columns * len(free))
    for k, f in enumerate(free):
        out[f * len(free) + k] = one_of(ring)
        for i, p in enumerate(pivots):
            out[p * len(free) + k] = ring.reduce(-form[2][i * columns + f])
    return (columns, len(free), out)


def solve_of(ring, a, b):
    n, k = a[0], b[1]
    if a[0] != a[1] or b[0] != n:
        return SHAPE
    joined = (n, n + k, [x for i in range(n) for x in a[2][i * n:(i + 1) * n] + b[2][i * k:(i + 1) * k]])
    try:
        form, pivots = reduced_form(ring, joined)
    except NotUnit:
        return ERROR
    if len(pivots) < n or (n > 0 and pivots[n - 1] != n - 1):
        return ERROR
    return write(ring, (n, k, [form[2][i * (n + k) + n + j] for i in range(n) for j in range(k)]))


def expected_for(ring, op, a, b=None):
    rows, columns = a[0], a[1]
    if op == "add":
        return entrywise(ring, a, b, lambda x, y: x + y)
    if op == "sub":
        return entrywise(ring, a, b, lambda x, y: x - y)
    if op == "mul":
        return product(ring, a, b)
    if op == "transpose":
        return write(ring, (columns, rows, [a[2][i * columns + j] for j in range(columns) for i in range(rows)]))
    if op in ("trace", "det") and rows != columns:
        return SHAPE
    if op == "trace":
        return ring.text(ring.reduce(sum((a[2][k * columns + k] for k in range(rows)), zero_of(ring))))
    if op == "det":
        if rows == 0:
            return ring.text(one_of(ring))
        if ring.kind == "mod" and not ring.is_field():
            try:
                return ring.text(det_mod(ring.modulus, a))
            except NotUnit:
                return ERROR
        return ring.text(ring.scalar(ring.dm(a).det()))
    if op == "rank":
        if ring.kind == "Z":
            return str(Ring("Q").dm((rows, columns, [Fraction(x) for x in a[2]])).rank() if rows and columns else 0)
        try:
            return str(len(reduced_form(ring, a)[1]))
        except NotUnit:
            return ERROR
    if op == "solve":
        return solve_of(ring, a, b)
    if op == "inv":
        if rows != columns:
            return SHAPE
        identity = (rows, rows, [one_of(ring) if i == j else zero_of(ring) for i in range(rows) for j in range(rows)])
        return solve_of(ring, a, identity)
    try:
        form, pivots = reduced_form(ring, a)
    except NotUnit:
        return ERROR
    if op == "rref":
        return write(ring, form) + " ; " + (",".join(map(str, pivots)) or "-")
    return write(ring, kernel_of(ring, a, form, pivots))


def make_case(rng):
    op = rng.choice(["add", "sub", "mul", "transpose", "trace", "det", "det", "rank", "rank", "rref", "rref", "kernel",
                     "inv", "inv", "solve", "solve"])
    field_only = op in ("rref", "kernel", "inv", "solve")
    roll = rng.random()
    if roll < 0.25 and not field_only:
        ring = Ring("Z")
    elif roll < 0.5:
        ring = Ring("Q")
    elif roll < 0.85:
        ring = Ring("mod", rng.choice(PRIMES))
    else:
        ring = Ring("mod", rng.choice(COMPOSITES))
    size = rng.choice([0, 1, 2, 3, 4, 5, 6, 9])
    rows, columns = size, size
    if op in ("add", "sub", "mul", "transpose", "rank", "rref", "kernel") or rng.random() < 0.05:
        rows, columns = rng.randint(0, 7), rng.randint(0, 7)
    a = random_matrix(rng, ring, rows, columns)
    b = None
    if op in ("add", "sub"):
        b = random_matrix(rng, ring, rows, columns) if rng.random() < 0.95 else random_matrix(rng, ring, rows + 1, columns)
    elif op == "mul":
        b = random_matrix(rng, ring, columns if rng.random() < 0.95 else columns + 1, rng.randint(0, 7))
    elif op == "solve":
        b = random_matrix(rng, ring, rows if rng.random() < 0.95 else rows + 1, rng.randint(0, 3))
    line = f"{op} {ring.name()} {write(ring, a)}" + (f" {write(ring, b)}" if b is not None else "")
    return line, expected_for(ring, op, a, b)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--driver", required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--batch", type=int, default=200)
    args = parser.parse_args()
    if sympy is None:
        print("fuzz/matrix.py: SymPy is missing (pip install sympy into .venv): skipped")
        return 0
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)  # determinants of 200-bit entries reach thousands of digits
    rng = random.Random(args.seed)
    done = 0
    while done < args.iterations:
        cases = [make_case(rng) for _ in range(min(args.batch, args.iterations - done))]
        lines = "".join(line + "\n" for line, _ in cases)
        try:
            run = subprocess.run([args.driver], input=lines, capture_output=True, text=True, timeout=900)
        except subprocess.TimeoutExpired:
            print(f"fuzz/matrix.py: the driver timed out (seed {args.seed}, cases {done}..{done + len(cases)})")
            return 1
        answers = run.stdout.splitlines()
        if run.returncode != 0 or len(answers) != len(cases):
            print(f"fuzz/matrix.py: the driver failed (status {run.returncode}, seed {args.seed}, cases from {done})")
            print(run.stderr[-2000:])
            return 1
        for k, ((line, expected), got) in enumerate(zip(cases, answers)):
            if got != expected:
                print(f"fuzz/matrix.py: DISAGREEMENT (seed {args.seed}, case {done + k})")
                print(f"  case:     {line[:4000]}")
                print(f"  expected: {str(expected)[:4000]}")
                print(f"  got:      {got[:4000]}")
                return 1
        done += len(cases)
    print(f"fuzz/matrix.py: {done} cases agree (seed {args.seed})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
