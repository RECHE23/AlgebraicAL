"""Comparative fuzzing of AlgebraicAL's matrix layer against SymPy and references written here.

Each case is one line of fuzz/matrix_driver.cpp's format (see the comment at the top of that file). The rings are the
integers, the rationals, prime fields (2, 3, small primes, 2^61 − 1, 2^64 − 59, a prime past one limb) and the
residues modulo composites. The matrices are random and adversarial: shapes up to 9 × 9 (empty ones among them),
entries from 0 to 200 bits, low ranks (products of thin random factors), zero columns and rows, rows repeated, and
square systems that are singular only modulo the prime.

The lattice reductions run over Z: the Hermite normal form against a reference written here by another algorithm
(Euclid's repeated division at each pivot; the form is unique), the Smith normal form against SymPy's invariant
factors, and the LLL reduction against SymPy's (the textbook algorithm on fractions, whose exchanges and size
reductions the library's integral version makes too, so the bases are equal) on independent rows, knapsack lattices
and parameters from just above 1/4 to just below 1; each transform is checked by its product and its determinant ±1.
SymPy 1.14 rounds `μ` with `math.floor`, which takes its rationals through a float and is wrong past 2^53 (once in
seven at 10^16); the oracle is SymPy's own LLL code with that one rounding made exact.

SymPy's DomainMatrix is the oracle over Z, Q and GF(p): determinants, ranks, reduced row echelon forms and their
pivots, inverses, solutions and characteristic polynomials (modulo a composite, the image of the integers', since
Berkowitz's algorithm divides nowhere); the kernel's basis is read from SymPy's reduced form (1 at each free column, minus
the form's entries at the pivots), the one basis with that shape. Over a composite modulus, the ring operators are
images of the integers' (computed here), and elimination has a reference written here that takes the first nonzero
entry of a column as its pivot and fails exactly where the library must, on a pivot that is not a unit. Without SymPy
the campaign says so and skips. The campaign is a pure function of --seed. A disagreement prints the seed, the case
number and the operation line, then exits with status 1:

    python3 fuzz/matrix.py --driver build/fuzz/fuzz/matrix_driver --seed S --iterations N
"""
import os

# SymPy picks python-flint for its ground types when it is installed (the GF(p) oracle needs it), and its
# DUP_Flint pseudo-division fails when the divisor is the longer: its own types keep it right.
os.environ.setdefault("SYMPY_GROUND_TYPES", "python")

import argparse
import math
import random
import subprocess
import sys
from fractions import Fraction

from oracles import missing

try:
    import sympy
    from sympy import GF, QQ, ZZ
    from sympy.matrices.normalforms import invariant_factors
    from sympy.polys.matrices import DomainMatrix
except ImportError:  # pragma: no cover
    sympy = None


def exact_lll():
    """SymPy's LLL with `⌊μ + 1/2⌋` computed exactly: its `math.floor` goes through a float on SymPy's rationals."""
    import inspect  # pylint: disable=import-outside-toplevel
    import sympy.polys.matrices.lll as module  # pylint: disable=import-outside-toplevel

    namespace = dict(module.__dict__)
    namespace["mfloor"] = lambda q: q.numerator // q.denominator
    exec(inspect.getsource(module._ddm_lll), namespace)  # pylint: disable=exec-used,protected-access
    return lambda a, delta: namespace["_ddm_lll"](a.rep.to_ddm(), delta=delta)[0]

PRIMES = [2, 3, 5, 7, 101, 65537, 2**61 - 1, 2**64 - 59, 2**89 - 1]
COMPOSITES = [4, 6, 12, 30, 64, 2**64, 1000003 * 1000033]
ERROR = "error: domain"
LLL = None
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


def pivot_mod(n, m, start, c):
    """The library's pivot row: the first unit of the column at or below start, else its first nonzero entry."""
    nonzero = [i for i in range(start, len(m)) if m[i][c] % n]
    return next((i for i in nonzero if math.gcd(m[i][c], n) == 1), nonzero[0] if nonzero else None)


def rref_mod(n, a):
    rows, columns, entries = a
    m = [list(entries[i * columns:(i + 1) * columns]) for i in range(rows)]
    pivots, r = [], 0
    for c in range(columns):
        if r == rows:
            break
        p = pivot_mod(n, m, r, c)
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
        p = pivot_mod(n, m, c, c)
        if p is None:
            return 0
        if p != c:
            m[p], m[c] = m[c], m[p]
            out = -out
        out = out * m[c][c] % n
        if c + 1 == size:  # the last pivot is a factor only
            break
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
    if op == "charpoly":
        if rows != columns:
            return SHAPE
        if rows == 0:
            return ring.text(one_of(ring))
        if ring.kind == "mod" and not ring.is_field():  # Berkowitz divides nowhere: the image of the integers'
            coefficients = [int(c) for c in Ring("Z").dm(a).charpoly()]
        else:
            coefficients = [ring.scalar(c) for c in ring.dm(a).charpoly()]
        return ",".join(ring.text(ring.reduce(c)) for c in reversed(coefficients))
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


# ---- lattices over Z


def hermite_reference(a):
    """The row Hermite normal form by Euclid's repeated division at each pivot (not Bézout's combinations)."""
    rows, columns, entries = a
    m = [list(entries[i * columns:(i + 1) * columns]) for i in range(rows)]
    r = 0
    for c in range(columns):
        if r == rows:
            break
        while True:
            nonzero = [i for i in range(r, rows) if m[i][c]]
            if not nonzero:
                break
            p = min(nonzero, key=lambda i: abs(m[i][c]))
            m[r], m[p] = m[p], m[r]
            for i in range(r + 1, rows):
                q = m[i][c] // m[r][c]
                if q:
                    m[i] = [x - q * y for x, y in zip(m[i], m[r])]
            if all(m[i][c] == 0 for i in range(r + 1, rows)):
                break
        if m[r][c] == 0:
            continue
        if m[r][c] < 0:
            m[r] = [-x for x in m[r]]
        for i in range(r):
            q = m[i][c] // m[r][c]
            m[i] = [x - q * y for x, y in zip(m[i], m[r])]
        r += 1
    return (rows, columns, [x for row in m for x in row])


def parse_matrix(text):
    shape, _, body = text.partition(":")
    rows, columns = (int(t) for t in shape.split("x"))
    return (rows, columns, [int(t) for t in body.split(",")] if body else [])


def integer_product(u, a):
    m, k, n = u[0], u[1], a[1]
    return (m, n, [sum(u[2][i * k + t] * a[2][t * n + j] for t in range(k)) for i in range(m) for j in range(n)])


class Reduction:
    """The expected form of a reduction, and a transform U checked by U · A = form and det U = ±1."""

    def __init__(self, ring, a, form):
        self.ring, self.a, self.form = ring, a, form

    def __str__(self):
        return self.form

    def matches(self, got):
        if self.form.startswith("error"):
            return got == self.form
        parts = got.split(" ; ")
        if len(parts) != 2 or parts[0] != self.form:
            return False
        u = parse_matrix(parts[1])
        size = self.a[0]
        if u[:2] != (size, size) or write(self.ring, integer_product(u, self.a)) != self.form:
            return False
        return size == 0 or abs(int(Ring("Z").dm(u).det())) == 1


def lll_reduced(b, delta):
    """Whether the rows of b are LLL-reduced for delta: |μ| ≤ 1/2 and Lovász's condition, in exact fractions."""
    rows, columns, entries = b
    star, norms = [], []
    for i in range(rows):
        row = entries[i * columns:(i + 1) * columns]
        w = [Fraction(x) for x in row]
        mu = Fraction(0)
        for j in range(i):
            mu = sum(x * y for x, y in zip(row, star[j])) / norms[j]
            if abs(mu) > Fraction(1, 2):
                return False
            w = [x - mu * y for x, y in zip(w, star[j])]
        norm = sum(x * x for x in w)
        if norm == 0 or (i > 0 and norm < (delta - mu * mu) * norms[-1]):
            return False
        star.append(w)
        norms.append(norm)
    return True


class Reduced:
    """An LLL-reduced basis of a's lattice, not a given one: U · A = B with det U = ±1, and B reduced for delta."""

    def __init__(self, ring, a, delta):
        self.ring, self.a, self.delta = ring, a, delta

    def __str__(self):
        return f"an LLL-reduced basis for delta = {self.delta} ; its transform"

    def matches(self, got):
        parts = got.split(" ; ")
        if len(parts) != 2:
            return False
        b, u = parse_matrix(parts[0]), parse_matrix(parts[1])
        rows = self.a[0]
        if b[:2] != self.a[:2] or u[:2] != (rows, rows) or write(self.ring, integer_product(u, self.a)) != parts[0]:
            return False
        return rows == 0 or (abs(int(Ring("Z").dm(u).det())) == 1 and lll_reduced(b, self.delta))


def lattice_matrix(rng, rows, columns):
    if rng.random() < 0.25 and rows >= 2:  # a knapsack lattice: the identity beside a column of large weights
        bits = rng.choice([10, 30, 60])
        weights = [rng.randint(1, 2**bits) for _ in range(rows)]
        scale = rng.choice([1, 2**10])
        return (rows, rows + 1, [int(i == j) if j < rows else scale * weights[i]
                                 for i in range(rows) for j in range(rows + 1)])
    bits = rng.choice([2, 4, 8, 20, 40])
    return (rows, columns, [rng.randint(-(2**bits), 2**bits) for _ in range(rows * columns)])


def lattice_case(rng, op):
    ring = Ring("Z")
    if op == "hnf":
        if rng.random() < 0.3:  # the modular method: at least 8 columns, at least as many rows
            columns = rng.randint(8, 12)
            a = random_matrix(rng, ring, columns + rng.randint(0, 3), columns)
        else:
            a = random_matrix(rng, ring, rng.randint(0, 6), rng.randint(0, 6))
        a = (a[0], a[1], [x % 2**20 - 2**19 if abs(x) > 2**20 else x for x in a[2]])
        return f"hnf Z {write(ring, a)}", Reduction(ring, a, write(ring, hermite_reference(a)))
    if op == "smith":
        size = rng.randint(8, 10) if rng.random() < 0.2 else None
        a = random_matrix(rng, ring, size or rng.randint(0, 5), size or rng.randint(0, 5))
        a = (a[0], a[1], [x % 2**12 - 2**11 if abs(x) > 2**12 else x for x in a[2]])
        rows, columns = a[0], a[1]
        factors = [abs(int(f)) for f in invariant_factors(Ring("Z").dm(a).to_Matrix())] if rows and columns else []
        factors += [0] * (min(rows, columns) - len(factors))
        return f"smith Z {write(ring, a)}", write(ring, (rows, columns, [factors[i] if i == j else 0
                                                                          for i in range(rows)
                                                                          for j in range(columns)]))
    rows = rng.randint(0, 6) if op == "lll" else rng.randint(0, 14)
    columns = rows + rng.randint(0, 3) if rng.random() < 0.9 else max(rows - 1, 0)
    a = lattice_matrix(rng, rows, columns)
    if op == "lllf" and rows >= 2 and rng.random() < 0.3:  # large entries, where the floating-point pass works
        weights = [rng.randint(1, 2**rng.choice([100, 200, 400])) for _ in range(rows)]
        a = (rows, rows + 1, [int(i == j) if j < rows else weights[i] for i in range(rows) for j in range(rows + 1)])
    if rows >= 2 and rng.random() < 0.1:  # a dependent row
        i, k = rng.sample(range(rows), 2)
        a[2][k * a[1]:(k + 1) * a[1]] = [2 * x for x in a[2][i * a[1]:(i + 1) * a[1]]]
    delta = rng.choice([Fraction(3, 4), Fraction(3, 4), Fraction(99, 100), Fraction(1, 2), Fraction(26, 100),
                        Fraction(1, 4), Fraction(1)])
    line = f"{op} Z {write(ring, a)} {delta.numerator}/{delta.denominator}"
    if not Fraction(1, 4) < delta < 1:
        return line, Reduction(ring, a, SHAPE)
    independent = rows == 0 or (rows <= a[1] and Ring("Q").dm((rows, a[1], [Fraction(x) for x in a[2]])).rank() == rows)
    if not independent:
        return line, Reduction(ring, a, ERROR)
    if rows == 0:
        return line, Reduction(ring, a, write(ring, a))
    if op == "lllf":
        return line, Reduced(ring, a, delta)
    reduced = LLL(ring.dm(a), QQ(delta.numerator, delta.denominator))
    out = [int(c) for row in reduced for c in row]
    return line, Reduction(ring, a, write(ring, (rows, a[1], out)))


def make_case(rng):
    if rng.random() < 0.3:
        return lattice_case(rng, rng.choice(["hnf", "smith", "lll", "lll", "lllf"]))
    op = rng.choice(["add", "sub", "mul", "transpose", "trace", "det", "det", "rank", "rank", "rref", "rref", "kernel",
                     "inv", "inv", "solve", "solve", "charpoly", "charpoly"])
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
    if op == "det" and ring.kind == "Z" and rng.random() < 0.3:
        size = rng.choice([16, 17, 24])  # the multimodular method, from order 16
    if op == "charpoly" and ring.kind in ("Z", "Q") and rng.random() < 0.3:
        size = rng.choice([12, 13, 16, 20])  # the multimodular method (over Q, on d · A), from order 12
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
        missing("fuzz/matrix.py: SymPy is missing (pip install sympy into .venv)")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)  # determinants of 200-bit entries reach thousands of digits
    global LLL  # pylint: disable=global-statement
    LLL = exact_lll()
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
            if not (expected.matches(got) if isinstance(expected, (Reduction, Reduced)) else got == expected):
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
