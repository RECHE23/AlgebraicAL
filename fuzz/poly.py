"""Comparative fuzzing of AlgebraicAL's polynomial layer against SymPy and references written here.

Each case is one line of fuzz/poly_driver.cpp's format (see the comment at the top of that file). The rings are the
integers, the rationals, prime fields (2, 3, small primes, 2^61 − 1, random primes of up to 130 bits) and the residues
modulo composites (powers of two, products, a prime squared). The polynomials are random and adversarial: degrees up
to 30 (up to 90 for products, past every Kronecker crossover), coefficients from 0 to 300 bits, sparse ones, trailing
zeros on input, shared factors for the GCDs and the resultants, repeated roots for the discriminants, divisors whose
leading coefficient is not a unit modulo a composite. Those to factor are products of random factors with
multiplicities (multiples of the characteristic among them), random polynomials (up to degree 60 over GF(p)),
classics (x^n ± 1, and x^4 − 10x^2 + 1, irreducible over Z but split modulo every prime), and, over Z and Q,
polynomials with ten modular factors or more for van Hoeij's recombination (products of eight to fourteen small
factors, Swinnerton-Dyer polynomials of degree 16 and 32, shifted, and their products).

SymPy is the oracle over Z, Q and GF(p): division, pseudo-division, GCDs, resultants and discriminants (SymPy's
discriminant over GF(p) takes the derivative's true degree, so the expected value is brought to its formal degree here;
its resultant has the sign wrong when the first polynomial has the smaller degree and both are odd, so it is asked the
other way). Bézout's coefficients are SymPy's too (both run Euclid's algorithm), checked by their identity when an
operand is zero, where SymPy fails. Square-free decompositions, factorisations, irreducibility and roots are SymPy's
(roots from its linear factors), each factor normalised as the library gives it and the list put in the library's order.
Real roots are checked against SymPy's count and multiplicities (Poly.intervals) and Sturm's count on each interval or
ball, on products of nearby linear factors (dyadic roots among them, some repeated) and on Mignotte's polynomials
besides those to factor. Over a composite modulus, the ring operators and pseudo-division are images of the integers'
(computed here), and division has a reference written here that fails exactly on a leading coefficient that is not a
unit. Gröbner bases are SymPy's for small systems; larger ones (up to five generators of six terms, in three variables
over Q or in lex and four otherwise, over primes from 2 to just below 2^62, all of which F4 serves, in each order)
compare groebner_basis, whose F4, multimodular and FGLM paths SymPy does not share, with Buchberger's algorithm alone,
in the driver. Without SymPy or
python-flint the campaign says so and skips. The campaign is a pure function of --seed. A disagreement prints the seed,
the case number and the operation line, then exits with status 1:

    python3 fuzz/poly.py --driver build/fuzz/fuzz/poly_driver --seed S --iterations N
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
    import mpmath
    import sympy
    from sympy import QQ, ZZ, Poly
    from sympy.polys.orderings import monomial_key
except ImportError:  # pragma: no cover
    sympy = None
try:
    import flint  # the oracle of the factorisation over GF(p)
except ImportError:  # pragma: no cover
    flint = None

X = sympy.Symbol("x") if sympy is not None else None
PRIMES = [2, 3, 5, 7, 13, 101, 65537, 2**61 - 1]
COMPOSITES = [4, 6, 8, 9, 12, 15, 16, 30, 49, 64, 2**64, 3 * 2**70, 1000003 * 1000033, (2**61 - 1) ** 2]


# ---- rings: reduction of a coefficient, its text, and SymPy's domain


class Ring:
    def __init__(self, kind, modulus=None):
        self.kind, self.modulus = kind, modulus

    def name(self):
        return {"Z": "Z", "Q": "Q"}.get(self.kind, str(self.modulus))

    def reduce(self, c):
        return c % self.modulus if self.kind in ("P", "C") else c

    def text(self, c):
        if self.kind == "Q":
            return str(c.numerator) if c.denominator == 1 else f"{c.numerator}/{c.denominator}"
        return str(self.reduce(c))

    def is_field(self):
        return self.kind in ("Q", "P")

    def sympy(self, p):
        coefficients = [self.reduce(c) for c in reversed(p)] or [0]
        if self.kind == "Q":
            return Poly([sympy.Rational(c.numerator, c.denominator) for c in coefficients], X, domain=QQ)
        if self.kind == "P":
            return Poly(coefficients, X, modulus=self.modulus)
        return Poly(coefficients, X, domain=ZZ)

    def from_sympy(self, poly):
        out = [self.from_sympy_coefficient(c) for c in reversed(poly.all_coeffs())]
        return trim(self, out)

    def from_sympy_coefficient(self, c):
        if self.kind == "Q":
            c = sympy.Rational(c)
            return Fraction(int(c.p), int(c.q))
        return self.reduce(int(c))


def trim(ring, p):
    p = [ring.reduce(c) for c in p]
    while p and p[-1] == 0:
        p.pop()
    return p


def text(ring, p):
    p = trim(ring, p)
    return ",".join(ring.text(c) for c in p) if p else "0"


def write(ring, p):
    """The polynomial as the driver reads it, sometimes with zeros after the leading coefficient."""
    return text(ring, p) + (",0" * 2 if p and random.random() < 0.1 else "")


# ---- arithmetic on coefficient lists (the constant first), exact, then reduced


def add(ring, a, b):
    n = max(len(a), len(b))
    return trim(ring, [(a[k] if k < len(a) else 0) + (b[k] if k < len(b) else 0) for k in range(n)])


def neg(ring, a):
    return trim(ring, [-c for c in a])


def mul(ring, a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(ring, out)


def derivative(ring, a):
    return trim(ring, [k * a[k] for k in range(1, len(a))])


def evaluate(ring, a, x):
    value = 0
    for c in reversed(a):
        value = ring.reduce(value * x + c)
    return ring.reduce(value)


def compose(ring, a, b):
    out = []
    for c in reversed(a):
        out = add(ring, mul(ring, out, b), [c])
    return out


def degree(p):
    return len(p) - 1


def div_rem_reference(ring, a, b):
    """Division modulo any n: by the leading coefficient's inverse, or None when one is needed and it is not a unit."""
    n = ring.modulus
    if len(a) < len(b):
        return [], a
    try:
        inverse = pow(b[-1], -1, n)
    except ValueError:
        return None
    r, q = list(a), [0] * max(len(a) - len(b) + 1, 0)
    for at in range(len(a) - len(b), -1, -1):
        c = r[at + len(b) - 1] * inverse % n
        q[at] = c
        for j in range(len(b)):
            r[at + j] = (r[at + j] - c * b[j]) % n
    return trim(ring, q), trim(ring, r[: len(b) - 1])


# ---- random operands


def coefficient(rng, ring, bits=None):
    if ring.kind in ("P", "C"):
        if rng.randrange(6) == 0:
            return rng.choice([0, 1, ring.modulus - 1, -rng.randrange(ring.modulus)])
        return rng.randrange(ring.modulus)
    bits = bits if bits is not None else rng.choice([1, 2, 4, 8, 31, 64, 65, 130, 300])
    value = rng.getrandbits(bits) * rng.choice([1, -1])
    if ring.kind == "Q":
        return Fraction(value, rng.choice([1, 1, 2, 3, 6, rng.getrandbits(bits) + 1]))
    return value


def poly(rng, ring, top=None, bits=None):
    deg = rng.randrange(-1, (top if top is not None else rng.choice([2, 5, 12, 30])) + 1)
    sparse = rng.randrange(4) == 0
    out = [0 if sparse and rng.randrange(3) else coefficient(rng, ring, bits) for _ in range(deg + 1)]
    if out:
        while ring.reduce(out[-1]) == 0:
            out[-1] = coefficient(rng, ring, bits)
    return trim(ring, out)


def ring_for(rng, op):
    kinds = {"divrem": "QPC", "gcdext": "QP", "gcd": "ZQP", "res": "ZQP", "disc": "ZQP", "content": "ZQ",
             "sqf": "ZQPPC", "factor": "ZZQPPC", "irred": "PPPC",
             "roots": "ZQPPPC", "realroots": "ZQ", "realballs": "ZQ", "complexroots": "ZQ"}
    kind = rng.choice(kinds.get(op, "ZQPC"))
    if kind == "P":
        return Ring("P", rng.choice(PRIMES + [sympy.randprime(2, 2 ** rng.choice([8, 32, 64, 130]))]))
    if kind == "C":
        return Ring("C", rng.choice(COMPOSITES))
    return Ring(kind)


def related_pair(rng, ring, top=8):
    """Two polynomials with a common factor, often, so that GCDs and resultants are not trivial."""
    a, b = poly(rng, ring, top, 40), poly(rng, ring, top, 40)
    if rng.randrange(2):
        g = poly(rng, ring, 6, 20)
        a, b = mul(ring, a, g), mul(ring, b, g)
    return a, b


# ---- the cases


class Bezout:
    """A check of g ; s ; t when an operand is zero (SymPy's gcdex fails there): s·a + t·b = g, g monic, the other
    coefficient zero, and s = 1 when both operands are zero."""

    def __init__(self, ring, a, b):
        self.ring, self.a, self.b = ring, a, b

    def __str__(self):
        return "s·a + t·b = g, g monic, with t = 0 when b is zero and s = 0 when a is"

    def matches(self, got):
        ring = self.ring
        parts = got.split(" ; ")
        if len(parts) != 3:
            return False
        g, s, t = (parse(ring, part) for part in parts)
        if not self.a and not self.b:
            return g == [] and s == [ring.reduce(1)] and t == []
        monic = g and g[-1] == 1
        if not monic or add(ring, mul(ring, s, self.a), mul(ring, t, self.b)) != g:
            return False
        return t == [] and degree(s) == 0 if not self.b else s == [] and degree(t) == 0


class RealRoots:
    """A check of the real roots' intervals or balls against SymPy: as many as its distinct real roots (from
    Poly.intervals), increasing and pairwise disjoint, each holding exactly one root of the square-free part (Sturm's
    count on the closed interval, less the roots at the ends of an open one), the multiplicities SymPy's in order;
    a ball's radius at most 2^(lead(midpoint) − P' + 3) for its own precision P' ≥ P (more where roots lie close),
    zero for the root 0."""

    def __init__(self, ring, a, precision=None):
        self.ring, self.a, self.precision = ring, a, precision

    def __str__(self):
        balls = f" in balls of {self.precision} bits" if self.precision else ""
        return f"the real roots of {self.a}, isolated{balls}"

    def matches(self, got):
        if not self.a:
            return got == "error: domain"
        f = sympy.Poly(self.ring.sympy(self.a).as_expr(), sympy.Symbol("x"), domain="QQ")
        if f.degree() < 1:
            return got == "none"
        square_free = f.sqf_part()
        expected = [k for _, k in f.intervals()]
        if got == "none":
            return expected == []
        items = []
        for part in got.split(" ; "):
            body, _, m = part.rpartition("^")
            x, y = (Fraction(t) for t in body.split(","))
            items.append((x, y, int(m)))
        if [m for _, _, m in items] != expected:
            return False
        previous = None
        for x, y, _ in items:
            if self.precision is not None:
                if y < 0 or (x == 0 and y != 0):
                    return False
                if x != 0 and y > Fraction(2) ** (floor_log2(abs(x)) - self.precision + 3):
                    # More bits only to part close roots: still within 2^-P of the root's magnitude.
                    return False
                low, high, closed = x - y, x + y, True
            else:
                low, high, closed = x, y, False
            if low > high:
                return False
            if low == high:
                if square_free.eval(low) != 0:
                    return False
            else:
                count = square_free.count_roots(low, high)
                if not closed:
                    count -= (square_free.eval(low) == 0) + (square_free.eval(high) == 0)
                if count != 1:
                    return False
            if previous is not None:
                p_low, p_high = previous
                if p_high > low or (p_high == low and (closed or p_low == p_high == low == high)):
                    return False
            previous = (low, high)
        return True


class ComplexRoots:
    """A check of the complex roots by certificates, without an oracle: the multiplicities add up to the degree, as
    many real roots (imaginary part exactly 0) as SymPy counts, the rectangles pairwise disjoint, and the sum and the
    product of the rectangles (interval arithmetic in fractions, each root as often as its multiplicity) holding
    −a_(n−1)/a_n and (−1)^n a_0/a_n."""

    def __init__(self, ring, a, precision):
        self.ring, self.a, self.precision = ring, a, precision

    def __str__(self):
        return f"the complex roots of {self.a} in balls of {self.precision} bits"

    def matches(self, got):
        if not self.a:
            return got == "error: domain"
        c = [Fraction(x) for x in self.a]
        n = len(c) - 1
        if n < 1:
            return got == "none"
        roots = []
        for part in got.split(" ; "):
            body, _, m = part.rpartition("^")
            re, re_r, im, im_r = (Fraction(t) for t in body.split(","))
            if re_r < 0 or im_r < 0:
                return False
            roots.append(((re - re_r, re + re_r), (im - im_r, im + im_r), int(m)))
        if sum(m for _, _, m in roots) != n:
            return False
        f = sympy.Poly(self.ring.sympy(self.a).as_expr(), sympy.Symbol("x"), domain="QQ")
        if sum(1 for _, (low, high), _ in roots if low == high == 0) != f.sqf_part().count_roots():
            return False
        for i, (x, y, _) in enumerate(roots):
            for u, v, _ in roots[:i]:
                if x[0] <= u[1] and u[0] <= x[1] and y[0] <= v[1] and v[0] <= y[1]:
                    return False

        def times(a, b):  # the product of two intervals
            ends = [p * q for p in a for q in b]
            return (min(ends), max(ends))

        def plus(a, b):
            return (a[0] + b[0], a[1] + b[1])

        total = ((Fraction(0), Fraction(0)), (Fraction(0), Fraction(0)))
        product = ((Fraction(1), Fraction(1)), (Fraction(0), Fraction(0)))
        for x, y, m in roots:
            for _ in range(m):
                total = (plus(total[0], x), plus(total[1], y))
                re, im = product
                product = (plus(times(re, x), times(im, (-y[1], -y[0]))), plus(times(re, y), times(im, x)))
        s, p = -c[n - 1] / c[n], (-1) ** n * c[0] / c[n]
        return (total[0][0] <= s <= total[0][1] and total[1][0] <= 0 <= total[1][1] and
                product[0][0] <= p <= product[0][1] and product[1][0] <= 0 <= product[1][1])


def complex_roots_poly(rng, ring):
    """A polynomial for the complex roots: one to factor; or products of 0 as a root, quadratics (x − a)² + b with
    roots of very different sizes, tight clusters K·q² + 1 and parts q²·(K·q + 1) of several square-free parts."""
    choice = rng.randrange(5)
    if choice == 0:
        return factor_poly(rng, ring)
    out = [1]
    if choice == 1 or rng.randrange(3) == 0:  # 0 among the roots
        out = [0] * rng.randrange(1, 3) + out
    for _ in range(rng.randrange(1, 4)):
        a, b = rng.randrange(-4, 5), rng.choice([1, 2, 3, 10 ** rng.randrange(1, 40)])
        q = [a * a + b, -2 * a, 1]
        if choice == 2:  # sizes far apart: x² + 2^(2s) or 2^(2s)·x² + 1
            s = rng.randrange(1, 200)
            q = [4 ** s, 0, 1] if rng.randrange(2) else [1, 0, 4 ** s]
        elif choice == 3:  # a tight cluster: K·q² + 1
            k = 10 ** rng.randrange(10, 60)
            q = [k * t for t in mul(ring, q, q)]
            q[0] += 1
        elif choice == 4:  # two square-free parts with close roots: q²·(K·q + 1)
            k = 10 ** rng.randrange(10, 60)
            near = [k * t for t in q]
            near[0] += 1
            q = mul(ring, mul(ring, q, q), near)
        out = mul(ring, out, q)
    if rng.randrange(2):  # a real root or two besides
        for _ in range(rng.randrange(1, 3)):
            out = mul(ring, out, [-rng.randrange(-9, 10), rng.choice([1, 2, 3])])
    return trim(ring, [Fraction(c) if ring.kind == "Q" else c for c in out])


class Algebraic:
    """A check of an operation on real algebraic numbers against SymPy: α and β are SymPy's real roots (CRootOf),
    evaluated to 120 digits. A sum, difference, product or quotient must come with a primitive, irreducible minimal
    polynomial (positive leading coefficient) that has exactly one root in the returned ball (Sturm's count), and the
    ball must hold α O β to within 10^-100 of its magnitude; an order must agree with the values (equal only when the
    operands are one root); a quotient by zero raises. For pow and root, b is the integer k and j unused: α^k (raising
    for α = 0 and k < 0), or the real k-th root (raising for an even k and α < 0)."""

    def __init__(self, op, a, i, b, j):
        self.op, self.a, self.i, self.b, self.j = op, a, i, b, j

    def __str__(self):
        if self.op in ("pow", "root"):
            return f"root {self.i} of {self.a} {self.op} {self.b}"
        return f"root {self.i} of {self.a} {self.op} root {self.j} of {self.b}"

    @staticmethod
    def root(p, k):
        x = sympy.Symbol("x")
        return sympy.Poly(list(reversed(p)), x).sqf_part().real_roots()[k]

    def matches(self, got):
        if self.op in ("pow", "root"):
            va, k = self.root(self.a, self.i).evalf(120), self.b
            if self.op == "pow":
                if va == 0 and k < 0:
                    return got == "error: domain"
                return self.ball_holds(got, va ** k if k != 0 else sympy.Integer(1))
            if k % 2 == 0 and va < 0:
                return got == "error: domain"
            return self.ball_holds(got, sympy.sign(va) * abs(va) ** sympy.Rational(1, k))
        alpha, beta = self.root(self.a, self.i), self.root(self.b, self.j)
        va, vb = alpha.evalf(120), beta.evalf(120)
        if self.op == "cmp":
            if (self.a, self.i) == (self.b, self.j) or sympy.simplify(alpha - beta) == 0:
                return got == "0"
            return got == ("-1" if va < vb else "1")
        if self.op == "div" and vb == 0:
            return got == "error: domain"
        expected = {"add": va + vb, "sub": va - vb, "mul": va * vb, "div": va / vb if vb != 0 else 0}[self.op]
        return self.ball_holds(got, expected)

    @staticmethod
    def ball_holds(got, expected):
        if " ; " not in got:
            return False
        poly_text, ball_text = got.split(" ; ")
        coefficients = [int(c) for c in poly_text.split(",")]
        mid, rad = (Fraction(t) for t in ball_text.split(","))
        x = sympy.Symbol("x")
        f = sympy.Poly(list(reversed(coefficients)), x)
        _, factors = f.factor_list()
        if coefficients[-1] <= 0 or math.gcd(*coefficients) != 1 or len(factors) != 1 or factors[0][1] != 1:
            return False
        if f.count_roots(mid - rad, mid + rad) != 1:
            return False
        slack = abs(sympy.Float(expected, 120)) * sympy.Float(10, 120) ** -100 + sympy.Float(10, 120) ** -110
        return abs(sympy.Rational(mid.numerator, mid.denominator) - expected) <= \
            sympy.Rational(rad.numerator, rad.denominator) + slack


class ComplexAlgebraic:
    """A check of an operation on complex algebraic numbers, against mpmath's roots at 130 digits. The driver gives the
    operands' balls, so the operands are the roots of a and b inside them, one each. A result must come with a
    primitive, irreducible minimal polynomial (positive leading coefficient, SymPy's factorisation), exactly one of
    whose roots lies in its ball, which must hold the value to within 10^-100 of its magnitude; eq must say whether
    the values agree; a quotient by zero and a negative power of zero raise."""

    digits = 130

    def __init__(self, op, a, i, b, j):
        self.op, self.a, self.i, self.b, self.j = op, a, i, b, j

    def __str__(self):
        return f"root {self.i} of {self.a} {self.op} {self.b} {self.j}"

    @staticmethod
    def balls(text):
        """(real midpoint, radius, imaginary midpoint, radius) as mpf."""
        (rm, rr), (im, ir) = (tuple(Fraction(t) for t in part.split(",")) for part in text.split(" ; "))
        return tuple(mpmath.mpf(v.numerator) / v.denominator for v in (rm, rr, im, ir))

    @staticmethod
    def inside(value, rm, rr, im, ir, slack):
        return abs(value.real - rm) <= rr + slack and abs(value.imag - im) <= ir + slack

    @classmethod
    def roots(cls, p):
        """The distinct complex roots of an integer polynomial (from the constant up), to 130 digits."""
        x = sympy.Symbol("x")
        f = sympy.Poly(list(reversed(p)), x).sqf_part()
        if f.degree() == 1:
            c = f.all_coeffs()
            return [mpmath.mpc(-mpmath.mpf(int(c[1])) / int(c[0]))]
        return mpmath.polyroots([int(c) for c in f.all_coeffs()], maxsteps=400, extraprec=4 * cls.digits)

    @classmethod
    def operand(cls, p, text):
        balls = cls.balls(text)
        found = [r for r in cls.roots(p) if cls.inside(mpmath.mpc(r), *balls, mpmath.mpf(10) ** -110)]
        return mpmath.mpc(found[0]) if len(found) == 1 else None

    def matches(self, got):
        with mpmath.workdps(self.digits):
            return self.check(got)

    def check(self, got):
        parts = got.split(" | ")
        if not self.parse_operands(parts):
            return False
        va, vb = self.first, self.second
        tiny = mpmath.mpf(10) ** -100
        if parts[0] == "error: domain":
            return (self.op == "div" and abs(vb) < tiny) or (self.op == "pow" and self.b < 0 and abs(va) < tiny)
        if self.op == "eq":
            return parts[0] == ("1" if abs(va - vb) < tiny else "0")
        expected = {"add": lambda: va + vb, "sub": lambda: va - vb, "mul": lambda: va * vb, "div": lambda: va / vb,
                    "pow": lambda: va ** self.b, "conj": lambda: mpmath.conj(va),
                    "re": lambda: mpmath.mpc(va.real), "im": lambda: mpmath.mpc(va.imag)}[self.op]()
        if parts[0].count(" ; ") != 2:
            return False
        poly_text, rest = parts[0].split(" ; ", 1)
        coefficients = [int(c) for c in poly_text.split(",")]
        _, factors = sympy.Poly(list(reversed(coefficients)), sympy.Symbol("x")).factor_list()
        if coefficients[-1] <= 0 or math.gcd(*coefficients) != 1 or len(factors) != 1 or factors[0][1] != 1:
            return False
        balls = self.balls(rest)
        held = [r for r in self.roots(coefficients) if self.inside(mpmath.mpc(r), *balls, mpmath.mpf(10) ** -110)]
        return len(held) == 1 and self.inside(expected, *balls, abs(expected) * tiny + mpmath.mpf(10) ** -110)

    def parse_operands(self, parts):
        """The operands, from the balls the driver printed after the answer."""
        self.first = self.operand(self.a, parts[1]) if len(parts) > 1 else None
        self.second = None
        if self.first is None:
            return False
        if self.op in ("add", "sub", "mul", "div", "eq"):
            self.second = self.operand(self.b, parts[2]) if len(parts) > 2 else None
            return self.second is not None
        return True


def complex_algebraic_poly(rng):
    """A polynomial with complex roots: x^2 + c, x^2 + b·x + c with b^2 < 4c, x^k ± c, x^4 + 1, a random cubic or
    quartic; at times times x (a root 0) or a linear factor."""
    choice = rng.randrange(5)
    if choice == 0:
        out = [rng.choice([1, 2, 3, 5]), 0, 1]
    elif choice == 1:
        b = rng.randrange(-3, 4)
        out = [b * b // 4 + rng.randrange(1, 6), b, 1]
    elif choice == 2:
        k = rng.choice([3, 4, 5, 6])
        out = [rng.choice([-3, -2, 2, 3])] + [0] * (k - 1) + [1]
    elif choice == 3:
        out = [1, 0, 0, 0, 1]
    else:
        out = [rng.randrange(-4, 5) or 1 for _ in range(rng.choice([4, 5]))]
    if rng.randrange(6) == 0:
        out = mul(Ring("Z"), out, [rng.choice([0, -1, 2]), 1])
    return out


def complex_algebraic_case(rng):
    op = rng.choice(["add", "sub", "mul", "div", "pow", "conj", "re", "im", "eq"])
    a = complex_algebraic_poly(rng)
    x = sympy.Symbol("x")
    count_a = sympy.Poly(list(reversed(a)), x).sqf_part().degree()  # the distinct complex roots
    i = rng.randrange(count_a)
    if op == "pow":
        k = rng.randrange(-4, 7)
        return f"calg pow {','.join(map(str, a))} {i} {k}", ComplexAlgebraic(op, a, i, k, 0)
    if op in ("conj", "re", "im"):
        return f"calg {op} {','.join(map(str, a))} {i}", ComplexAlgebraic(op, a, i, None, 0)
    b = a if rng.randrange(4) == 0 else complex_algebraic_poly(rng)
    j = i if b is a and rng.randrange(2) else rng.randrange(sympy.Poly(list(reversed(b)), x).sqf_part().degree())
    line = f"calg {op} {','.join(map(str, a))} {i} {','.join(map(str, b))} {j}"
    return line, ComplexAlgebraic(op, a, i, b, j)


def algebraic_poly(rng):
    """A polynomial with a real root: x^k − c, a product of small linear and quadratic factors, or a random cubic
    times x^2 − c; degree at most 4."""
    choice = rng.randrange(3)
    if choice == 0:
        k = rng.choice([2, 2, 3, 4])
        return [-rng.choice([2, 3, 5, 6, 7, 10, 12])] + [0] * (k - 1) + [rng.choice([1, 1, 2, 3])]
    if choice == 1:
        out = [rng.randrange(-5, 6), rng.choice([1, 2, 3])]
        if rng.randrange(2):
            out = mul(Ring("Z"), out, [-rng.choice([2, 3, 5]), 0, 1])
        return out
    return mul(Ring("Z"), [rng.randrange(-3, 4) or 1, rng.randrange(-3, 4)], [-rng.choice([2, 3, 7]), 0, 1])


def algebraic_case(rng):
    op = rng.choice(["add", "sub", "mul", "div", "cmp", "pow", "root"])
    a = algebraic_poly(rng)
    if op in ("pow", "root"):
        x = sympy.Symbol("x")
        i = rng.randrange(len(sympy.Poly(list(reversed(a)), x).sqf_part().real_roots()))
        k = rng.randrange(-6, 9) if op == "pow" else rng.randrange(1, 6)
        return f"alg {op} {','.join(map(str, a))} {i} {k}", Algebraic(op, a, i, k, 0)
    b = a if rng.randrange(5) == 0 else algebraic_poly(rng)
    x = sympy.Symbol("x")
    count_a = len(sympy.Poly(list(reversed(a)), x).sqf_part().real_roots())
    count_b = len(sympy.Poly(list(reversed(b)), x).sqf_part().real_roots())
    i, j = rng.randrange(count_a), rng.randrange(count_b)
    if b is a and rng.randrange(2):
        j = i
    line = f"alg {op} {','.join(map(str, a))} {i} {','.join(map(str, b))} {j}"
    return line, Algebraic(op, a, i, b, j)


def floor_log2(x):
    """⌊log2 x⌋ of a positive Fraction."""
    e = x.numerator.bit_length() - x.denominator.bit_length()
    return e if x >= Fraction(2) ** e else e - 1


def real_roots_poly(rng, ring):
    """A polynomial for the real roots: one to factor, or roots close together (products of a·x − b for nearby
    b / a, dyadic ones among them, some repeated), or Mignotte's x^n − 2(a·x − 1)^2 with two roots near 1/a."""
    choice = rng.randrange(4)
    if choice == 0:
        a = rng.choice([2, 4, 8, 3, 50, 2 ** 20, 1000003])
        b = rng.randrange(-5 * a, 5 * a)
        out = [1]
        for k in range(rng.randrange(1, 7)):
            factor = [-(b + k * rng.choice([1, 1, 2])), a] if rng.randrange(3) else [-rng.randrange(-9, 10), 1]
            for _ in range(rng.choice([1, 1, 2])):
                out = mul(ring, out, [ring.reduce(c) if ring.kind != "Q" else Fraction(c) for c in factor])
        return out
    if choice == 1:
        n, a = rng.randrange(3, 12), rng.choice([10, 50, 100, 1000])
        out = [-2, 4 * a, -2 * a * a] + [0] * (n - 2)  # x^n − 2(a·x − 1)^2, n ≥ 3
        out[n] = 1
        return trim(ring, [Fraction(c) if ring.kind == "Q" else c for c in out])
    return factor_poly(rng, ring)


def factor_poly(rng, ring):
    """A polynomial to factor: a product of random factors with multiplicities (multiples of small primes among
    them, for the p-th roots), now and then a random polynomial or a classic (x^n − 1, x^n + 1, x^4 − 10x^2 + 1)."""
    choice = rng.randrange(10)
    if choice == 0:
        return poly(rng, ring, rng.choice([0, 3, 8, 16]), rng.choice([4, 20, 64]))
    if choice == 1:
        n = rng.randrange(1, 25)
        return trim(ring, [rng.choice([-1, 1])] + [0] * (n - 1) + [1])
    if choice == 2:
        return trim(ring, [1, 0, -10, 0, 1])
    if choice == 3 and ring.kind == "P":
        return poly(rng, ring, 60)  # past Newton's division threshold, for the Frobenius table
    if choice == 4 and ring.kind in ("Z", "Q") and rng.randrange(2) == 0:
        return many_factors(rng, ring)
    out = [coefficient(rng, ring, 8) or 1]
    out = trim(ring, out) or [1]
    total = 0
    for _ in range(rng.randrange(0, 5)):
        f = poly(rng, ring, rng.choice([1, 1, 2, 3, 4]), rng.choice([2, 4, 8, 20]))
        if degree(f) < 1:
            continue
        m = rng.choice([1, 1, 1, 2, 3])
        if ring.kind == "P" and ring.modulus <= 7 and rng.randrange(3) == 0:
            m = ring.modulus * rng.choice([1, 1, 2])
        if total + m * degree(f) > 40:
            continue
        total += m * degree(f)
        for _ in range(m):
            out = mul(ring, out, f)
    return out


def swinnerton_dyer(radicands):
    """Π (x ± √a ± √b …), irreducible over Z, split into factors of degree at most 2 modulo every prime."""
    s = [0, 1]
    for a in radicands:
        even, odd = [0] * len(s), [0] * len(s)
        for i, c in enumerate(s):
            for k in range(i + 1):
                term = c * math.comb(i, k) * a ** (k // 2)
                if k % 2 == 0:
                    even[i - k] += term
                else:
                    odd[i - k] += term
        z = Ring("Z")
        s = add(z, mul(z, even, even), neg(z, mul(z, [a], mul(z, odd, odd))))
    return s


def shift(ring, f, t):
    """f(x + t)."""
    return compose(ring, f, [t, 1])


def many_factors(rng, ring):
    """A polynomial with ten modular factors or more, for van Hoeij's recombination: a product of many linear and
    quadratic factors with small coefficients, or Swinnerton-Dyer polynomials (of degree 16 and 32), shifted, times
    one another or a small factor."""
    z = Ring("Z")
    if rng.randrange(2) == 0:
        out = [rng.choice([1, 2, 3])]
        for _ in range(rng.randrange(8, 15)):
            f = [rng.randint(-6, 6) for _ in range(rng.choice([2, 3]))] + [rng.choice([1, 1, 2, 3])]
            out = mul(z, out, trim(z, f) or [1])
        out = trim(z, out)
    else:
        sd = swinnerton_dyer(rng.choice([[2, 3, 5, 7], [2, 3, 5, 7], [2, 3, 5, 7, 11], [2, 3, 7, 11]]))
        out = shift(z, sd, rng.randint(-2, 2))
        extra = rng.randrange(3)
        if extra == 1 and degree(sd) == 16:
            out = mul(z, out, shift(z, sd, rng.choice([-3, 3, 4])))
        elif extra == 2:
            out = mul(z, out, [rng.randint(-5, 5), rng.choice([1, 2])])
    scale = rng.choice([1, 1, 3])
    return [Fraction(c, scale) for c in out] if ring.kind == "Q" else out


def normalise(ring, f):
    """A factor as the library gives it: primitive with a positive leading coefficient over Z, monic otherwise."""
    if ring.kind == "Z":
        c = math.gcd(*f) * (1 if f[-1] > 0 else -1)
        return [x // c for x in f]
    if ring.kind == "Q":
        return [x / f[-1] for x in f]
    inverse = pow(f[-1], -1, ring.modulus)
    return trim(ring, [x * inverse for x in f])


def order_key(ring, f):
    """The library's order of factors: by degree, then by coefficients from the leading one down (over Q, those of
    the primitive integer multiple)."""
    if ring.kind == "Q":
        scale = math.lcm(*(x.denominator for x in f))
        f = normalise(Ring("Z"), [int(x * scale) for x in f])
    return (len(f), list(reversed(f)))


def factor_expected(ring, a, op):
    if ring.kind == "C":
        return "error: domain"
    if op == "irred":
        return "1" if degree(a) >= 1 and ring.sympy(a).is_irreducible else "0"
    if not a:
        return ring.text(0)
    poly_ = ring.sympy(a)
    found = poly_.sqf_list()[1] if op == "sqf" else poly_.factor_list()[1]
    parts = [(normalise(ring, ring.from_sympy(f)), m) for f, m in found]
    if op == "sqf":
        parts.sort(key=lambda part: part[1])
    else:
        parts.sort(key=lambda part: order_key(ring, part[0]))
    if ring.kind == "Z":
        unit = math.gcd(*a) * (1 if a[-1] > 0 else -1)
    else:
        unit = a[-1]
    return " ; ".join([ring.text(unit)] + [f"{text(ring, f)}^{m}" for f, m in parts])


def roots_expected(ring, a):
    """The roots in the ring's field from SymPy's linear factors (rational roots over Z and Q), increasing."""
    if ring.kind == "C" or not a:
        return "error: domain"
    found = []
    for f, m in ring.sympy(a).factor_list()[1]:
        f = ring.from_sympy(f)
        if degree(f) == 1:
            if ring.kind == "P":
                found.append((-f[0] * pow(f[1], -1, ring.modulus) % ring.modulus, m))
            else:
                found.append((-Fraction(f[0]) / f[1], m))
    found.sort()
    return " ; ".join(f"{ring.text(r) if ring.kind != 'Z' else Ring('Q').text(r)}^{m}" for r, m in found) or "none"


def parse(ring, part):
    if part == "0":
        return []
    if ring.kind == "Q":
        return [Fraction(c) for c in part.split(",")]
    return [int(c) for c in part.split(",")]


def mpoly_text(ring, terms):
    return "|".join(".".join(map(str, e)) + ":" + ring.text(c) for e, c in terms) or "0"


class MFactor:
    """A check of a multivariate factorisation against SymPy's factor_list over Z and Q, python-flint's
    nmod_mpoly.factor over a prime field: the unit (over Z the content with the leading coefficient's sign, over a
    field the leading coefficient, in the monomial order) and the factors with their multiplicities, each primitive
    with a positive leading coefficient over Z, monic over a field, in any order."""

    def __init__(self, ring, order, n, poly):
        self.ring, self.order, self.n, self.poly = ring, order, n, poly

    def __str__(self):
        return f"the factorisation of {self.poly.as_expr()} over {self.ring.name()}"

    def normal(self, f):
        terms = f.terms(order=monomial_key(self.order))
        lead = terms[0][1]
        if self.ring.kind == "Q":
            return frozenset((e, Fraction(int(sympy.Rational(c / lead).p), int(sympy.Rational(c / lead).q)))
                             for e, c in terms), 1
        sign = -1 if lead < 0 else 1
        return frozenset((e, sign * int(c)) for e, c in terms), sign

    def field_expected(self):
        """The unit and the factors over GF(p), by python-flint, each made monic in the monomial order."""
        p, key = self.ring.modulus, monomial_key(self.order)
        ctx = flint.nmod_mpoly_ctx.get(tuple(f"y{i}" for i in range(self.n)), modulus=p)
        terms = {e: int(c) % p for e, c in self.poly.terms()}
        _, factors = ctx.from_dict(terms).factor()
        expected = {}
        for f, m in factors:
            d = {tuple(int(x) for x in e): int(c) for e, c in f.to_dict().items()}
            inverse = pow(d[max(d, key=key)], -1, p)
            normal = frozenset((e, c * inverse % p) for e, c in d.items())
            expected[normal] = expected.get(normal, 0) + int(m)
        return terms[max(terms, key=key)], expected

    def matches(self, got):
        if self.ring.kind == "P":
            unit, expected = self.field_expected()
            parts = got.split(" ; ")
            found = {}
            for part in parts[1:]:
                body, _, m = part.rpartition("^")
                k = frozenset((tuple(int(x) for x in e.split(".")), int(c))
                              for e, c in (t.split(":") for t in body.split("|")))
                found[k] = found.get(k, 0) + int(m)
            return parts[0] == str(unit) and found == expected
        unit, factors = self.poly.factor_list()
        expected = {}
        for f, m in factors:
            key, sign = self.normal(f)
            expected[key] = expected.get(key, 0) + m
            unit = unit * sign ** m
        lead = self.poly.terms(order=monomial_key(self.order))[0][1]
        if self.ring.kind == "Q":
            unit = lead
        parts = got.split(" ; ")
        if parts[0] != self.ring.text(Fraction(int(sympy.Rational(unit).p), int(sympy.Rational(unit).q))
                                      if self.ring.kind == "Q" else int(unit)):
            return False
        found = {}
        for part in parts[1:]:
            body, _, m = part.rpartition("^")
            key = frozenset((tuple(int(x) for x in e.split(".")), Fraction(c) if self.ring.kind == "Q" else int(c))
                            for e, c in (t.split(":") for t in body.split("|")))
            found[key] = found.get(key, 0) + int(m)
        return found == expected


def mfactor_case(rng):
    """A product of one to three small factors in one to four variables, some squared, times a constant and at
    times a variable, over Z, Q or a prime field (where a factor is at times raised to the p-th power)."""
    kind = rng.choice(["Z", "Z", "Q", "P", "P"])
    # Below 2^31 over GF(p): python-flint's factor sorts its factors through C ints.
    ring = Ring(kind, rng.choice([q for q in PRIMES if q < 2**31] + [2**31 - 1]) if kind == "P" else None)
    n = rng.choice([1, 2, 2, 3, 3, 4])
    order = rng.choice(["lex", "grlex", "grevlex"])
    symbols = sympy.symbols(f"y0:{n}")
    domain = sympy.QQ if kind == "Q" else sympy.ZZ
    reach = rng.choice([1, 2, 3])

    def draw():
        out = {}
        for _ in range(rng.randint(2, 4)):
            e = tuple(rng.randint(0, reach) for _ in range(n))
            c = rng.choice([c for c in range(-5, 6) if c])
            out[e] = Fraction(c, rng.choice([1, 1, 2, 3])) if kind == "Q" else c
        return sympy.Poly.from_dict(out, *symbols, domain=domain)

    product = sympy.Poly.from_dict({(0,) * n: rng.choice([1, 1, -1, 2, -6, 12])}, *symbols, domain=domain)
    for _ in range(rng.randint(1, 3)):
        f = draw()
        if f.is_zero:
            continue
        power = rng.choice([1, 1, 1, 2])
        if kind == "P" and ring.modulus <= 5 and rng.randrange(4) == 0:
            power = ring.modulus
        product = product * f ** power
    if rng.randrange(4) == 0:
        product = product * sympy.Poly(symbols[rng.randrange(n)], *symbols, domain=domain)
    if kind == "P":
        product = product.trunc(ring.modulus)
    if product.is_zero:
        product = sympy.Poly.from_dict({(0,) * n: 1}, *symbols, domain=domain)
    terms = []
    for e, c in product.terms(order=monomial_key(order)):
        terms.append((e, Fraction(int(sympy.Rational(c).p), int(sympy.Rational(c).q)) if kind == "Q" else int(c)))
    return f"mfactor {ring.name()} {order} {n} {mpoly_text(ring, terms)}", MFactor(ring, order, n, product)


def mpoly_case(rng):
    """A product of two polynomials in one to four variables, dense or sparse, its terms in a random order."""
    kind = rng.choice(["Z", "Z", "Q", "P", "C"])
    ring = Ring(kind, rng.choice(PRIMES) if kind == "P" else rng.choice(COMPOSITES) if kind == "C" else None)
    n = rng.randint(1, 4)
    order = rng.choice(["lex", "grlex", "grevlex"])
    reach = rng.choice([2, 4, 8, 60, 2000])  # small boxes go to the dense array, wide ones to the heap

    def draw():
        out = {}
        for _ in range(rng.choice([0, 1, 3, 10, 40])):
            e = tuple(rng.randint(0, reach) for _ in range(n))
            c = coefficient(rng, ring, rng.choice([4, 64, 200]))
            if ring.reduce(c) != 0:
                out[e] = ring.reduce(c)
        return out

    a, b = draw(), draw()
    symbols = sympy.symbols(f"y0:{n}")
    domain = sympy.QQ if kind == "Q" else sympy.ZZ
    product = (sympy.Poly.from_dict(a or {(0,) * n: 0}, *symbols, domain=domain) *
               sympy.Poly.from_dict(b or {(0,) * n: 0}, *symbols, domain=domain))
    terms = [(e, ring.reduce(Fraction(int(c.numerator), int(c.denominator)) if kind == "Q" else int(c)))
             for e, c in product.terms(order=monomial_key(order))]
    terms = [(e, c) for e, c in terms if c != 0]
    line = f"mmul {ring.name()} {order} {n} {mpoly_text(ring, a.items())} {mpoly_text(ring, b.items())}"
    return line, mpoly_text(ring, terms)


def mpoly_exact_case(rng):
    """An exact quotient (of a product, or of one plus a term: then often none) or a GCD (of two products with a
    common factor), in one to three variables, over Z, Q or a prime field."""
    op = rng.choice(["mdiv", "mgcd"])
    kind = rng.choice(["Z", "Z", "Q", "P"])
    ring = Ring(kind, rng.choice(PRIMES) if kind == "P" else None)
    n = rng.randint(1, 3)
    order = rng.choice(["lex", "grlex", "grevlex"])
    reach = rng.choice([1, 2, 3, 6])
    symbols = sympy.symbols(f"y0:{n}")
    domain = sympy.QQ if kind == "Q" else sympy.ZZ

    def draw(terms):
        out = {}
        for _ in range(terms):
            e = tuple(rng.randint(0, reach) for _ in range(n))
            c = ring.reduce(coefficient(rng, ring, rng.choice([4, 4, 64])))
            if c != 0:
                out[e] = c
        return out or {(0,) * n: 1}

    def poly_of(d):
        if kind == "P":
            return sympy.Poly.from_dict({e: int(c) for e, c in d.items()}, *symbols, modulus=ring.modulus)
        return sympy.Poly.from_dict(d, *symbols, domain=domain)

    def terms_of(p):
        out = []
        for e, c in p.terms(order=monomial_key(order)):
            c = Fraction(int(c.numerator), int(c.denominator)) if kind == "Q" else ring.reduce(int(c))
            if c != 0:
                out.append((e, c))
        return out

    if op == "mdiv":
        a, b = draw(rng.randint(1, 6)), draw(rng.randint(1, 4))
        product = poly_of(a) * poly_of(b)
        if rng.randrange(3) == 0:
            product += poly_of(draw(1))
        if kind == "Z" and rng.randrange(4) == 0:
            b = {e: c * rng.choice([2, 3]) for e, c in b.items()}
        dividend = terms_of(product)
        quotient, remainder = poly_of(dict(dividend) or {(0,) * n: 0}).div(poly_of(b))
        exact = remainder.is_zero and (kind != "Z" or all(c.denominator == 1 for c in quotient.as_dict().values()))
        expected = mpoly_text(ring, terms_of(quotient)) if exact else "none"
        line = f"mdiv {ring.name()} {order} {n} {mpoly_text(ring, dividend)} {mpoly_text(ring, b.items())}"
        return line, expected
    g, a, b = draw(rng.randint(1, 4)), draw(rng.randint(1, 4)), draw(rng.randint(1, 4))
    if rng.randrange(3) == 0:  # a common root far out, y_i − c, beside cofactors of small coefficients
        i, c = rng.randrange(n), rng.randint(10 ** 4, 10 ** 6)
        g = {tuple(int(k == i) for k in range(n)): 1, (0,) * n: ring.reduce(-c)}
    f1, f2 = terms_of(poly_of(g) * poly_of(a)), terms_of(poly_of(g) * poly_of(b))
    shift1 = shift2 = None
    if f1 and f2 and rng.randrange(4) == 0:
        # Exponents of 10^9 and more: each operand moved by a monomial. The GCD is that of the parts without their
        # monomial contents (SymPy's dense polynomials could not hold the degrees), times the least of the contents.
        def content(terms):
            return tuple(min(e[k] for e, _ in terms) for k in range(n))

        def moved(terms, by):
            return [(tuple(x + y for x, y in zip(e, by)), c) for e, c in terms]

        big = [rng.choice([0, rng.randint(10 ** 9, 10 ** 12)]) for _ in range(n)]
        shift1, shift2 = big, [rng.choice([x, rng.randint(0, 10 ** 12)]) for x in big]
        c1, c2 = content(f1), content(f2)
        f1, f2 = moved(f1, [-x for x in c1]), moved(f2, [-x for x in c2])
        least = [min(x1 + y1, x2 + y2) for x1, y1, x2, y2 in zip(c1, shift1, c2, shift2)]
    h = terms_of(poly_of(dict(f1) or {(0,) * n: 0}).gcd(poly_of(dict(f2) or {(0,) * n: 0})))
    if shift1 is not None:
        f1, f2 = moved(f1, [x + y for x, y in zip(c1, shift1)]), moved(f2, [x + y for x, y in zip(c2, shift2)])
        h = moved(h, least)
    # Normalised in the order: over Z its leading coefficient positive, over a field monic.
    if h:
        lead = h[0][1]
        if kind == "Z":
            h = [(e, -c) for e, c in h] if lead < 0 else h
        else:
            inverse = Fraction(1) / lead if kind == "Q" else pow(lead, -1, ring.modulus)
            h = [(e, ring.reduce(c * inverse)) for e, c in h]
    line = f"mgcd {ring.name()} {order} {n} {mpoly_text(ring, f1)} {mpoly_text(ring, f2)}"
    return line, mpoly_text(ring, h)


def groebner_case(rng):
    """The reduced Gröbner basis of one to three small polynomials in one to three variables, over Q or a prime
    field, in a random order, its elements sorted by leading monomial (the greatest first), each monic."""
    kind = rng.choice(["Q", "P"])
    ring = Ring(kind, rng.choice(PRIMES) if kind == "P" else None)
    n = rng.randint(1, 3)
    order = rng.choice(["lex", "grlex", "grevlex"])
    symbols = sympy.symbols(f"y0:{n}")
    generators = []
    for _ in range(rng.randint(1, 3)):
        p = {}
        for _ in range(rng.randint(0, 3)):
            c = ring.reduce(coefficient(rng, ring, 4))
            if c != 0:
                p[tuple(rng.randint(0, 2) for _ in range(n))] = c
        generators.append(p)
    exprs = [sympy.Poly.from_dict({e: int(c) if kind == "P" else c for e, c in p.items()}, *symbols,
                                  domain=sympy.QQ).as_expr() for p in generators if p]
    line = f"mgb {ring.name()} {order} {n} " + ";".join(mpoly_text(ring, p.items()) for p in generators)
    if not exprs:
        return line, "none"
    options = {"modulus": ring.modulus} if kind == "P" else {"domain": sympy.QQ}
    basis = sympy.groebner(exprs, *symbols, order=order, **options)
    key = sympy.polys.orderings.monomial_key(order)
    out = []
    for g in basis.exprs:
        terms = sympy.Poly(g, *symbols, **options).terms(order=monomial_key(order))
        if kind == "Q":
            terms = [(e, Fraction(int(c.numerator), int(c.denominator))) for e, c in terms]
            lead = terms[0][1]
            terms = [(e, c / lead) for e, c in terms]
        else:
            terms = [(e, int(c) % ring.modulus) for e, c in terms]
            inverse = pow(terms[0][1], -1, ring.modulus)
            terms = [(e, c * inverse % ring.modulus) for e, c in terms]
        out.append(terms)
    out.sort(key=lambda t: key(t[0][0]), reverse=True)
    return line, " ; ".join(mpoly_text(ring, t) for t in out)


# Each below 2^62, where F4 serves: past it groebner_basis is Buchberger's algorithm itself, and the case compares
# nothing. 2^62 - 57 is the largest prime below.
GROEBNER_PRIMES = [2, 7, 101, 32003, 65537, 2**61 - 1, 2**62 - 57]
assert all(p < 2**62 for p in GROEBNER_PRIMES), "F4 serves only primes below 2^62"


def groebner_compare_case(rng):
    """Larger systems than SymPy answers quickly: two to five polynomials of up to six terms in two or three variables
    over Q or in lex, up to four otherwise, over a prime below 2**62 (where F4 and FGLM serve), in each order. The
    driver computes the basis both by groebner_basis (F4, the multimodular method over Q, FGLM for lex) and by
    Buchberger's algorithm alone, and answers `agree` when the reduced bases are the same."""
    kind = rng.choice(["Q", "P"])
    ring = Ring(kind, rng.choice(GROEBNER_PRIMES) if kind == "P" else None)
    order = rng.choice(["lex", "grlex", "grevlex"])
    # Buchberger's algorithm grows fastest over Q (its coefficients swell) and in lex: fewer variables there.
    n = rng.randint(2, 3 if kind == "Q" or order == "lex" else 4)
    top = 3 if n == 2 else 2
    generators = []
    for _ in range(rng.randint(2, 5 if n <= 3 else 4)):
        p = {}
        for _ in range(rng.randint(1, 6 if n == 2 else 4)):
            c = ring.reduce(coefficient(rng, ring, 4))
            if c != 0:
                p[tuple(rng.randint(0, top) for _ in range(n))] = c
        generators.append(p)
    line = f"mgbcmp {ring.name()} {order} {n} " + ";".join(mpoly_text(ring, p.items()) for p in generators)
    return line, "agree"


def make_case(rng):
    if rng.randrange(20) == 0:
        return algebraic_case(rng)
    if rng.randrange(30) == 0:
        return complex_algebraic_case(rng)
    if rng.randrange(10) == 0:
        return rng.choice([mpoly_case, mpoly_exact_case, groebner_case, groebner_compare_case, mfactor_case])(rng)
    op = rng.choice(["add", "sub", "mul", "mul", "mul", "divrem", "divrem", "pdivrem", "gcd", "gcd", "gcdext", "res",
                     "res", "disc", "deriv", "compose", "eval", "content", "sqf", "factor", "factor", "irred",
                     "roots", "realroots", "realballs", "complexroots"])
    ring = ring_for(rng, op)
    name = ring.name()
    if op in ("add", "sub", "mul"):
        top = rng.choice([3, 10, 30, 90]) if op == "mul" else None
        a, b = poly(rng, ring, top), poly(rng, ring, top)
        result = {"add": lambda: add(ring, a, b), "sub": lambda: add(ring, a, neg(ring, b)),
                  "mul": lambda: mul(ring, a, b)}[op]()
        return f"{op} {name} {write(ring, a)} {write(ring, b)}", text(ring, result)
    if op == "realroots":
        a = real_roots_poly(rng, ring)
        return f"realroots {name} {write(ring, a)}", RealRoots(ring, a)
    if op == "realballs":
        a, bits = real_roots_poly(rng, ring), rng.choice([2, 10, 53, 100, 300, 1000, 3000])
        return f"realballs {name} {write(ring, a)} {bits}", RealRoots(ring, a, bits)
    if op == "complexroots":
        a, bits = complex_roots_poly(rng, ring), rng.choice([2, 8, 24, 53, 100, 300])
        return f"complexroots {name} {write(ring, a)} {bits}", ComplexRoots(ring, a, bits)
    if op == "roots":
        a = factor_poly(rng, ring)
        return f"roots {name} {write(ring, a)}", roots_expected(ring, a)
    if op in ("sqf", "factor", "irred"):
        a = factor_poly(rng, ring)
        return f"{op} {name} {write(ring, a)}", factor_expected(ring, a, op)
    if op == "deriv":
        a = poly(rng, ring)
        return f"deriv {name} {write(ring, a)}", text(ring, derivative(ring, a))
    if op == "eval":
        a, x = poly(rng, ring), coefficient(rng, ring)
        return f"eval {name} {write(ring, a)} {ring.text(x)}", ring.text(evaluate(ring, a, x))
    if op == "compose":
        a, b = poly(rng, ring, 6, 30), poly(rng, ring, 4, 30)
        return f"compose {name} {write(ring, a)} {write(ring, b)}", text(ring, compose(ring, a, b))
    if op == "content":
        a = poly(rng, ring)
        if rng.randrange(2):
            a = mul(ring, a, [coefficient(rng, ring, 50)])
        if ring.kind == "Z":
            c = math.gcd(*a) if a else 0
            primitive = [x // c for x in a] if a else []
        else:
            c = Fraction(math.gcd(*(x.numerator for x in a)), math.lcm(*(x.denominator for x in a))) if a else 0
            primitive = [x / c for x in a] if a else []
        return f"content {name} {write(ring, a)}", f"{ring.text(Fraction(c) if ring.kind == 'Q' else c)} ; " \
            f"{text(ring, primitive)}"
    if op in ("divrem", "pdivrem"):
        a, b = poly(rng, ring), poly(rng, ring, rng.choice([0, 3, 10]))
        if rng.randrange(3) == 0:
            b, a = a, mul(ring, a, b)
        line = f"{op} {name} {write(ring, a)} {write(ring, b)}"
        if not b:
            return line, "error: domain"
        if op == "pdivrem":
            # Over a composite modulus, the image of the integers' pseudo-division of the representatives.
            lift = Ring("Z") if ring.kind == "C" else ring
            q, r = lift.sympy(a).pdiv(lift.sympy(b))
            return line, f"{text(ring, lift.from_sympy(q))} ; {text(ring, lift.from_sympy(r))}"
        if ring.kind == "C":
            out = div_rem_reference(ring, a, b)
            return line, "error: domain" if out is None else f"{text(ring, out[0])} ; {text(ring, out[1])}"
        q, r = ring.sympy(a).div(ring.sympy(b))
        return line, f"{text(ring, ring.from_sympy(q))} ; {text(ring, ring.from_sympy(r))}"
    if op == "gcd":
        a, b = related_pair(rng, ring)
        return f"gcd {name} {write(ring, a)} {write(ring, b)}", text(ring, ring.from_sympy(
            ring.sympy(a).gcd(ring.sympy(b))))
    if op == "gcdext":
        a, b = related_pair(rng, ring)
        line = f"gcdext {name} {write(ring, a)} {write(ring, b)}"
        if not a or not b:
            return line, Bezout(ring, a, b)
        s, t, g = ring.sympy(a).gcdex(ring.sympy(b))
        return line, " ; ".join(text(ring, ring.from_sympy(part)) for part in (g, s, t))
    if op == "res":
        a, b = related_pair(rng, ring, rng.choice([1, 4, 8]))
        # SymPy 1.14 has the sign wrong when the first polynomial has the smaller degree and both degrees are odd
        # (x³ + 2x + 1 and x⁵ + x² + 3 give −221; Sylvester's determinant is 221): it is asked with the larger first.
        if a and b and degree(a) < degree(b):
            value = ring.sympy(b).resultant(ring.sympy(a)) * (-1) ** (degree(a) * degree(b))
        else:
            value = ring.sympy(a).resultant(ring.sympy(b))
        return f"res {name} {write(ring, a)} {write(ring, b)}", ring.text(ring.from_sympy_coefficient(value))
    # disc: often with a repeated factor
    a = poly(rng, ring, rng.choice([1, 3, 8]), 40)
    if rng.randrange(3) == 0:
        g = poly(rng, ring, 3, 20)
        a = mul(ring, a, mul(ring, g, g))
    value = ring.from_sympy_coefficient(ring.sympy(a).discriminant()) if a else 0
    if ring.kind == "P" and degree(a) >= 1:
        # SymPy takes the derivative at its true degree; the formal degree n − 1 multiplies by lc^(n − 1 − deg a′).
        slope = derivative(ring, a)
        value = value * pow(a[-1], degree(a) - 1 - max(degree(slope), 0), ring.modulus)
    return f"disc {name} {write(ring, a)}", ring.text(value)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--driver", required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--batch", type=int, default=200)
    args = parser.parse_args()
    if sympy is None or flint is None:  # checked here, not at the first GF(p) factorisation drawn
        missing("fuzz/poly.py: SymPy or python-flint is missing (pip install sympy python-flint into .venv)")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)  # pseudo-remainders over Q reach thousands of digits
    rng = random.Random(args.seed)
    random.seed(args.seed)  # sympy.randprime and write() draw from the random module's own generator
    done = 0
    while done < args.iterations:
        cases = [make_case(rng) for _ in range(min(args.batch, args.iterations - done))]
        lines = "".join(line + "\n" for line, _ in cases)
        try:
            run = subprocess.run([args.driver], input=lines, capture_output=True, text=True, timeout=900)
        except subprocess.TimeoutExpired:
            print(f"fuzz/poly.py: the driver timed out (seed {args.seed}, cases {done}..{done + len(cases)})")
            return 1
        answers = run.stdout.splitlines()
        if run.returncode != 0 or len(answers) != len(cases):
            print(f"fuzz/poly.py: the driver failed (status {run.returncode}, seed {args.seed}, cases from {done})")
            print(run.stderr[-2000:])
            return 1
        for k, ((line, expected), got) in enumerate(zip(cases, answers)):
            if not (expected.matches(got) if isinstance(expected, (Bezout, RealRoots, ComplexRoots, Algebraic, ComplexAlgebraic, MFactor)) else got == expected):
                print(f"fuzz/poly.py: DISAGREEMENT (seed {args.seed}, case {done + k})")
                print(f"  case:     {line[:4000]}")
                print(f"  expected: {str(expected)[:4000]}")
                print(f"  got:      {got[:4000]}")
                return 1
        done += len(cases)
    print(f"fuzz/poly.py: {done} cases agree (seed {args.seed})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
