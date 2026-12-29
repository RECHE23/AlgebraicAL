"""Comparative fuzzing of AlgebraicAL's real layer against an exact reference written here, and against mpmath.

Each case is one line of fuzz/real_driver.cpp's format (see the comment at the top of that file). The reference
computes each result exactly, with integers and fractions.Fraction, and rounds it once by the definition of the mode;
mpmath (libmp's mpf_add, mpf_mul, mpf_div, mpf_sqrt at the same precision) checks the same results in the four
directed modes and to nearest where it has them. The operands are random and adversarial: mantissas of 1 to 300 bits,
precisions of 1 to 300 bits, exponents far apart (the sum's sticky bit), exact cancellations, ties of every mode
(values one bit past the precision, half-integers), the special values, rationals with odd and power-of-two
denominators, decimal text with and without point and exponent (exponents far out read through Ziv's loop, checked by
their round trip), doubles of every kind (subnormal, near the overflow, ties between two doubles), and exponents near
±2^61 for the range errors. The elementary functions are checked against mpmath past the precision, bracketed, and
rounded by each mode; the balls by containment (exact values of the four operations at the operands' corners and
midpoints, mpmath's bounds of the functions at the ends, the midpoint and an interior point of the argument's ball),
the radius of an exact operand, and indeterminate answers only where a pole or a domain's edge allows them. The
intervals of two doubles by containment too: exact values at the operands' bounds and at interior points, bounds
never NaN nor subnormal, no wider than a few ulps for single doubles, the whole line only for a divisor holding 0.

The campaign is a pure function of --seed. A disagreement prints the seed, the case number and the operation line,
then exits with status 1:

    python3 fuzz/real.py --driver build/fuzz/fuzz/real_driver --seed S --iterations N
"""
import argparse
import math
import random
import struct
import subprocess
import sys
import zlib
from fractions import Fraction

from oracles import missing, required

try:
    import mpmath
    from mpmath import libmp
except ImportError:  # mpmath is optional: the exact reference stands alone
    mpmath = libmp = None

MODES = ["ne", "na", "tz", "tp", "tn", "az"]
LIMIT = 2 ** 61
NAN = ("nan",)
RANGE = "error: range"
DOMAIN = "error: domain"
MPMATH_MODES = {"ne": "n", "tz": "d", "tp": "c", "tn": "f", "az": "u"}


class Range(Exception):
    """A finite result whose leading bit lies beyond ±2^61."""


def inf(neg):
    return ("inf", neg)


def zero(neg):
    return ("zero", neg)


def fin(neg, m, e):
    """±m·2^e canonical: m odd and positive."""
    shift = (m & -m).bit_length() - 1
    m >>= shift
    e += shift
    if abs(e + m.bit_length() - 1) > LIMIT:
        raise Range
    return ("fin", neg, m, e)


def text(v):
    if v[0] == "nan":
        return "nan"
    if v[0] == "inf":
        return "-inf" if v[1] else "inf"
    if v[0] == "zero":
        return "-0" if v[1] else "0"
    return f"{'-' if v[1] else ''}{v[2]}:{v[3]}"


def carries(mode, neg, odd, above, tie, inexact):
    if mode == "ne":
        return above or (tie and odd)
    if mode == "na":
        return above or tie
    if mode == "tz":
        return False
    if mode == "tp":
        return inexact and not neg
    if mode == "tn":
        return inexact and neg
    return inexact


def round_int(neg, n, e, p, mode):
    """±n·2^e, n > 0 an integer, rounded to p bits."""
    lowest = e + n.bit_length() - p
    if e >= lowest:
        return fin(neg, n, e)
    shift = lowest - e
    q = n >> shift
    r = n - (q << shift)
    half = 1 << (shift - 1)
    q += carries(mode, neg, q & 1, r > half, r == half, r != 0)
    return fin(neg, q, lowest)


def floor_log2(a):
    """⌊log2 a⌋ for a positive Fraction."""
    t = a.numerator.bit_length() - a.denominator.bit_length()
    return t if a >= Fraction(2) ** t else t - 1


def round_fraction(neg, a, p, mode):
    """±a, a > 0 a Fraction, rounded to p bits."""
    lowest = floor_log2(a) - p + 1
    scaled = a / Fraction(2) ** lowest
    q = scaled.numerator // scaled.denominator
    r = scaled - q
    q += carries(mode, neg, q & 1, r > Fraction(1, 2), r == Fraction(1, 2), r != 0)
    return fin(neg, q, lowest)


def value(v):
    """The exact Fraction of a finite value."""
    if v[0] == "zero":
        return Fraction(0)
    x = Fraction(v[2]) * Fraction(2) ** v[3]
    return -x if v[1] else x


def from_fraction(x, p, mode, zero_neg=False):
    if x == 0:
        return zero(zero_neg)
    return round_fraction(x < 0, abs(x), p, mode)


def ref_round(x, p, mode):
    if x[0] != "fin":
        return x
    return round_int(x[1], x[2], x[3], p, mode)


def ref_add(x, y, p, mode):
    if x[0] == "nan" or y[0] == "nan" or (x[0] == "inf" and y[0] == "inf" and x[1] != y[1]):
        return NAN
    if x[0] == "inf" or y[0] == "inf":
        return x if x[0] == "inf" else y
    if x[0] == "zero" and y[0] == "zero":
        return zero(x[1] if x[1] == y[1] else mode == "tn")
    s = value(x) + value(y)
    if s == 0 and x[0] == "fin" and y[0] == "fin":
        return zero(mode == "tn")
    if x[0] == "zero" or y[0] == "zero":
        return ref_round(y if x[0] == "zero" else x, p, mode)
    return from_fraction(s, p, mode)


def negate(x):
    if x[0] == "nan":
        return x
    if x[0] == "fin":
        return ("fin", not x[1], x[2], x[3])
    return (x[0], not x[1])


def ref_mul(x, y, p, mode):
    neg = x[1] != y[1] if x[0] != "nan" and y[0] != "nan" else False
    if x[0] == "nan" or y[0] == "nan" or {x[0], y[0]} == {"inf", "zero"}:
        return NAN
    if x[0] == "inf" or y[0] == "inf":
        return inf(neg)
    if x[0] == "zero" or y[0] == "zero":
        return zero(neg)
    return round_int(neg, x[2] * y[2], x[3] + y[3], p, mode)


def ref_div(x, y, p, mode):
    if x[0] == "nan" or y[0] == "nan" or (x[0] == y[0] and x[0] in ("inf", "zero")):
        return NAN
    neg = x[1] != y[1]
    if x[0] == "inf" or y[0] == "zero":
        return inf(neg)
    if x[0] == "zero" or y[0] == "inf":
        return zero(neg)
    return round_fraction(neg, abs(value(x) / value(y)), p, mode)


def ref_sqrt(x, p, mode):
    if x[0] == "nan" or (x[0] != "zero" and x[1]):
        return NAN
    if x[0] in ("inf", "zero"):
        return x
    a = value(x)
    lowest = floor_log2(a) // 2 - p + 1
    b = a / Fraction(4) ** lowest
    q = math.isqrt(b.numerator * b.denominator) // b.denominator
    mid = (Fraction(2 * q + 1, 2)) ** 2
    q += carries(mode, False, q & 1, b > mid, b == mid, b != q * q)
    return fin(False, q, lowest)


def digits_of(x, d, mode):
    """The library's decimal text of a finite nonzero exact value: k from the leading digit, then d digits."""
    neg, a = x < 0, abs(x)
    k = math.floor(math.log10(a.numerator) - math.log10(a.denominator)) if a.denominator < 10 ** 300 else 0
    while Fraction(10) ** k > a:
        k -= 1
    while Fraction(10) ** (k + 1) <= a:
        k += 1
    scaled = a * Fraction(10) ** (d - 1 - k)
    q = scaled.numerator // scaled.denominator
    r = scaled - q
    q += carries(mode, neg, q & 1, r > Fraction(1, 2), r == Fraction(1, 2), r != 0)
    if q == 10 ** d:
        q, k = 10 ** (d - 1), k + 1
    s = str(q).rstrip("0") or "0"
    body = s[0] + ("." + s[1:] if len(s) > 1 else "")
    return f"{'-' if neg else ''}{body}e{k}"


def ref_str(x, p, d, mode):
    if x[0] == "nan":
        return "nan"
    if x[0] == "inf":
        return "-inf" if x[1] else "inf"
    if x[0] == "zero":
        return "-0" if x[1] else "0"
    return digits_of(value(x), d or ((p * 1234 + 4095) // 4096) + 1, mode)


def ref_double(x):
    if x[0] == "nan":
        return None
    if x[0] == "inf":
        f = -math.inf if x[1] else math.inf
    elif x[0] == "zero":
        f = -0.0 if x[1] else 0.0
    else:
        top = x[3] + x[2].bit_length() - 1
        if top > 1100:
            f = -math.inf if x[1] else math.inf
        elif top < -1100:
            f = -0.0 if x[1] else 0.0
        else:
            try:
                f = float(value(x))
            except OverflowError:
                f = -math.inf if x[1] else math.inf
            if f == 0:
                f = -0.0 if x[1] else 0.0
    return struct.pack(">d", f).hex()


def ref_toint(x, mode):
    if x[0] in ("nan", "inf"):
        return DOMAIN
    if x[0] == "zero":
        return "0"
    a = abs(value(x))
    q = a.numerator // a.denominator
    r = a - q
    q += carries(mode, x[1], q & 1, r > Fraction(1, 2), r == Fraction(1, 2), r != 0)
    return str(-q if x[1] else q)


def ref_cmp(x, y):
    if x[0] == "nan" or y[0] == "nan":
        return "u"

    def key(v):
        if v[0] == "inf":
            return (-2 if v[1] else 2, 0)
        return (0, value(v))
    a, b = key(x), key(y)
    return "<" if a < b else ">" if a > b else "="


def checked(f, *args):
    try:
        return text(f(*args))
    except Range:
        return RANGE


INVERSE_HYPERBOLIC = ("asin", "acos", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh")
SPECIAL = ("gamma", "lgamma", "digamma", "erf", "erfc")
GAMMAS = ("gamma", "lgamma", "digamma")


def compare_one(x):
    """The sign of |x| − 1 for a finite x."""
    if x[0] == "zero":
        return -1
    num, den = x[2] << max(x[3], 0), 1 << max(-x[3], 0)
    return (num > den) - (num < den)


def inverse_hyperbolic_special(op, x):
    """The special values of asin … atanh as IEEE 754 has them, std::range_error past the exponent range, or None."""
    if x[0] == "nan":
        return "nan"
    negative = x[1]
    if op in ("asin", "acos", "atanh"):
        if x[0] == "inf" or compare_one(x) > 0:
            return "nan"
        if op == "acos" and compare_one(x) == 0 and not negative:
            return "0"
        if op == "atanh" and compare_one(x) == 0:
            return "-inf" if negative else "inf"
        if x[0] == "zero" and op != "acos":
            return text(x)
        return None
    if op == "acosh":
        if negative or x[0] == "zero" or (x[0] == "fin" and compare_one(x) < 0):
            return "nan"
        if x[0] == "inf":
            return "inf"
        return "0" if compare_one(x) == 0 else None
    if x[0] == "zero":
        return "1:0" if op == "cosh" else text(x)
    if x[0] == "inf":
        if op == "cosh":
            return "inf"
        if op == "tanh":
            return "-1:0" if negative else "1:0"
        return text(x)
    if op in ("sinh", "cosh") and x[2].bit_length() + x[3] - 1 >= 62:
        return RANGE
    return None


def special_special(op, x):
    """The special values of gamma, lgamma, digamma, erf and erfc, std::range_error past the exponent range, the exact
    factorials, or None."""
    if x[0] == "nan":
        return "nan"
    negative = x[1]
    pole = x[0] == "zero" or (x[0] == "fin" and negative and x[3] >= 0)
    if op == "lgamma":
        if x[0] == "inf" or pole:
            return "inf"
        return "0" if x in (("fin", False, 1, 0), ("fin", False, 1, 1)) else None
    if op == "digamma":
        if (x[0] == "inf" and negative) or (pole and x[0] != "zero"):
            return "nan"
        if x[0] == "inf":
            return "inf"
        if x[0] == "zero":
            return "inf" if negative else "-inf"
        return None
    if op == "gamma":
        if x[0] == "inf":
            return "nan" if negative else "inf"
        if x[0] == "zero":
            return "-inf" if negative else "inf"
        if x[3] >= 0 and negative:
            return "nan"
        if x[2].bit_length() + x[3] - 1 >= 56:
            return RANGE
        return None
    if x[0] == "inf":
        if op == "erf":
            return "-1:0" if negative else "1:0"
        return "1:1" if negative else "0"
    if x[0] == "zero":
        return text(x) if op == "erf" else "1:0"
    if op == "erfc" and not negative and x[2].bit_length() + x[3] - 1 >= 31:
        return RANGE
    return None


def log_gamma_bounds(op, x, work):
    """ln |Γ(x)| or ψ(x) by mpmath at `work` bits, widened by 256 units and by an absolute 2^(16 − work) (1 + x²):
    near their zeros mpmath's error is absolute, so a tight but wrong bracket must not come out (a wide one makes
    the caller double the precision). None when the bracket holds 0."""
    mpmath.mp.prec = work + 20
    t = mpmath.ldexp(mpmath.mpf(-x[2] if x[1] else x[2]), x[3])
    v = mpmath.loggamma(t).real if op == "lgamma" else mpmath.digamma(t)
    slack = abs(v) * mpmath.mpf(2) ** (8 - work) + mpmath.mpf(2) ** (16 - work) * (1 + t * t)
    low, high = v - slack, v + slack
    if low <= 0 <= high:
        return None
    return [(bool(w._mpf_[0]), w._mpf_[1], w._mpf_[2]) for w in (low, high)]


def ref_transcendental(op, x, p, mode):
    """exp, log, pi, ln2 by mpmath at p + 100 bits, bracketed by one unit there each way: the expected text, None
    when the bracket straddles a rounding boundary (too close to call), or the special value."""
    if op == "exp":
        if x[0] == "nan":
            return "nan"
        if x[0] == "inf":
            return "0" if x[1] else "inf"
        if x[0] == "zero":
            return "1:0"
        if x[2].bit_length() + x[3] - 1 >= 62:
            return RANGE
    if op == "log":
        if x[0] == "nan" or (x[0] != "zero" and x[1]):
            return "nan"
        if x[0] == "zero":
            return "-inf"
        if x[0] == "inf":
            return "inf"
        if x == ("fin", False, 1, 0):
            return "0"
    if op in ("sin", "cos", "tan", "atan"):
        if x[0] == "nan" or (x[0] == "inf" and op != "atan"):
            return "nan"
        if x[0] == "zero":
            return "1:0" if op == "cos" else text(x)
        if op != "atan" and x[2].bit_length() + x[3] - 1 > 2 ** 24:
            return RANGE
    if op in INVERSE_HYPERBOLIC:
        special = inverse_hyperbolic_special(op, x)
        if special is not None:
            return special
    if op in SPECIAL:
        special = special_special(op, x)
        if special is not None:
            return special
        # (n − 1)! exactly while it could be a rounding boundary (as the library has it); past that, mpmath.
        m = (x[2] << x[3]) - 1 if op == "gamma" and x[3] >= 0 else -1
        if m >= 0 and (m.bit_length() <= 4 or m * (m.bit_length() - 4) <= p):
            try:
                return text(round_int(False, math.factorial(m), 0, p, mode))
            except Range:
                return RANGE
    if libmp is None:
        return None
    # Near 1 (e^x for a tiny x, ln x for x near 1) the result's distance to a boundary is about x's size or its
    # mantissa's: the working precision starts past it, and doubles while the bracket straddles a boundary.
    work = p + 100
    if x is not None and x[0] == "fin":
        work += max(0, -(x[3] + x[2].bit_length())) + x[2].bit_length()
    for _ in range(4):
        bounds = log_gamma_bounds(op, x, work) if op in ("lgamma", "digamma") else []
        if bounds is None:
            work *= 2
            continue
        for rnd in ("f", "c") if not bounds else ():
            if op == "exp":
                v = libmp.mpf_exp(mp(x), work, rnd)
            elif op == "log":
                v = libmp.mpf_log(mp(x), work, rnd)
            elif op in ("sin", "cos", "tan", "atan") or op in INVERSE_HYPERBOLIC or op in SPECIAL:
                v = getattr(libmp, "mpf_" + op)(mp(x), work, rnd)
            elif op == "pi":
                v = libmp.mpf_pi(work, rnd)
            else:
                v = libmp.mpf_ln2(work, rnd)
            sign, man, exp, _ = v
            # One unit of the working precision outward, in integers: exponents past 2^50 stay cheap (256 units for the
            # special functions, whose directed roundings mpmath does not promise).
            shift = work - man.bit_length()
            slack = 256 if op in SPECIAL else 1
            widened = (man << shift) + (slack if (rnd == "c") != bool(sign) else -slack)
            bounds.append((bool(sign), widened, exp - shift))
        try:
            low, high = (round_int(neg, m, e, p, mode) for neg, m, e in bounds)
        except Range:
            return RANGE
        if low == high:
            return text(low)
        work *= 2
    return None


# Generation.

def mantissa(rng, bits=None):
    bits = bits or rng.choice([1, 2, 3, 8, 24, 53, 54, 64, 100, 200, 300])
    m = rng.getrandbits(bits) | (1 << (bits - 1))
    return m if rng.random() < 0.7 else m | 1


def operand(rng, exponent_span=300):
    roll = rng.random()
    if roll < 0.03:
        return NAN
    if roll < 0.07:
        return inf(rng.random() < 0.5)
    if roll < 0.12:
        return zero(rng.random() < 0.5)
    m = mantissa(rng)
    e = rng.randint(-exponent_span, exponent_span) - m.bit_length() // 2
    return fin(rng.random() < 0.4, m, e)


def operand_text(x):
    return text(x)


def precision(rng):
    return rng.choice([1, 2, 3, 5, 10, 24, 53, 64, 100, 113, 200, 300])


def near_tie(rng, p):
    """A value one bit past p bits: a tie, or just off one."""
    m = (mantissa(rng, p) << 1) | 1
    m = (m << rng.choice([0, 0, 3])) + rng.choice([0, 0, 1, -1]) if rng.random() < 0.5 else m
    return fin(rng.random() < 0.5, max(m, 1), rng.randint(-60, 60))


def mp(x):
    if x[0] == "nan":
        return libmp.fnan
    if x[0] == "inf":
        return libmp.fninf if x[1] else libmp.finf
    if x[0] == "zero":
        return libmp.fzero
    return libmp.from_man_exp(-x[2] if x[1] else x[2], x[3])


def check_mpmath(op, p, mode, x, y, expected):
    """mpmath's answer, where it has the mode and the case is finite and nonzero, must agree."""
    if libmp is None or mode not in MPMATH_MODES or expected in (RANGE,):
        return True
    if any(v[0] != "fin" for v in (x, y) if v is not None) or expected in ("nan", "inf", "-inf", "0", "-0"):
        return True
    rnd = MPMATH_MODES[mode]
    if op == "add":
        r = libmp.mpf_add(mp(x), mp(y), p, rnd)
    elif op == "sub":
        r = libmp.mpf_sub(mp(x), mp(y), p, rnd)
    elif op == "mul":
        r = libmp.mpf_mul(mp(x), mp(y), p, rnd)
    elif op == "div":
        r = libmp.mpf_div(mp(x), mp(y), p, rnd)
    else:
        r = libmp.mpf_sqrt(mp(x), p, rnd)
    sign, man, exp, _ = r
    return expected == f"{'-' if sign else ''}{man}:{exp}"


def tiny_mantissa(rng, p):
    """A tiny argument's mantissa: of 1, 5 or p bits, or longer than the result (up to 40 bits more), halfway cases
    2^p + 1 and 2^p + 3 among them, whose tie falls on either side."""
    return rng.choice([lambda: mantissa(rng, rng.choice([1, 5, p])), lambda: mantissa(rng, p + rng.randint(1, 40)),
                       lambda: (1 << p) + rng.choice([1, 3])])()


def trigonometric_case(rng, p, mode):
    op = rng.choice(["sin", "cos", "tan", "atan"])
    roll = rng.random()
    if roll < 0.1:
        x = operand(rng)
    elif roll < 0.25:  # tiny
        x = fin(rng.random() < 0.5, tiny_mantissa(rng, p), -rng.randint(p // 2 + 2, p + 300) - 10)
    elif roll < 0.35:  # large: a long reduction
        x = fin(rng.random() < 0.5, mantissa(rng, 40), rng.randint(0, 3000))
    else:
        x = fin(rng.random() < 0.5, mantissa(rng, rng.choice([1, 8, 53, 100])), 0)
        x = fin(x[1], x[2], -x[2].bit_length() + rng.randint(-6, 8))
    return f"{op} {p} {mode} {text(x)}", ("transcendental", op, x, p, mode)


def inverse_hyperbolic_case(rng, p, mode):
    op = rng.choice(INVERSE_HYPERBOLIC)
    bounded = op in ("asin", "acos", "atanh")
    roll = rng.random()
    if roll < 0.1:
        x = operand(rng)
    elif roll < 0.25:  # tiny
        x = fin(rng.random() < 0.5, tiny_mantissa(rng, p), -rng.randint(p // 2 + 2, p + 300) - 10)
    elif roll < 0.4 and (bounded or op == "acosh"):  # near ±1, inside the domain
        k = rng.randint(4, 300)
        m = (1 << k) + (1 if op == "acosh" else -1) * rng.randint(1, min(1000, (1 << (k - 1))))
        x = fin(op != "acosh" and rng.random() < 0.5, m, -k)
    elif roll < 0.5 and not bounded:  # large
        if op in ("sinh", "cosh", "tanh"):
            x = fin(rng.random() < 0.5, mantissa(rng, 20), rng.randint(-10, 50))
        else:
            x = fin(op == "asinh" and rng.random() < 0.5, mantissa(rng, 40), rng.randint(0, 3000))
    else:
        bits = rng.choice([1, 8, 53, 100])
        m = mantissa(rng, bits)
        shift = rng.randint(-6, 0) if bounded else rng.randint(1 if op == "acosh" else -6, 8)
        x = fin(op != "acosh" and rng.random() < 0.5, m, -bits + shift)
    return f"{op} {p} {mode} {text(x)}", ("transcendental", op, x, p, mode)


def special_case(rng, p, mode):
    op = rng.choice(SPECIAL)
    roll = rng.random()
    if roll < 0.1:
        x = operand(rng)
    elif roll < 0.2:  # tiny
        x = fin(rng.random() < 0.5, mantissa(rng, rng.choice([1, 5, p])), -rng.randint(1, p + 300) - 10)
    elif roll < 0.25 and op in ("gamma", "digamma"):  # ±2^−k far below 2^−(p + 310): within 1 of ±2^k
        x = fin(rng.random() < 0.5, 1, -rng.randint(p + 310, p + 3000))
    elif roll < 0.3 and op in GAMMAS:  # integers: exact factorials, then Ziv's loop
        x = fin(rng.random() < 0.15, rng.randint(1, 400), 0)
    elif roll < 0.4 and op in GAMMAS:  # near a pole
        k = rng.randint(1, 120)
        x = fin(True, (rng.randint(1, 300) << k) + rng.choice([1, -1]) * rng.randint(1, 50), -k)
    elif roll < 0.5:  # large: past the saturation of erf, the asymptotic series of erfc, gamma's growth
        bits = rng.choice([1, 8, 53])
        top = {"gamma": 14, "lgamma": 40, "digamma": 30, "erf": 8, "erfc": 7}[op]
        x = fin(rng.random() < (0.5 if op != "erfc" else 0.3), mantissa(rng, bits), rng.randint(0, top) - bits + 1)
    else:
        bits = rng.choice([1, 8, 53, 100])
        x = fin(rng.random() < 0.4, mantissa(rng, bits), -bits + rng.randint(-6, 5))
    return f"{op} {p} {mode} {text(x)}", ("transcendental", op, x, p, mode)


def transcendental_case(rng, p, mode):
    if rng.random() < 0.25:
        return special_case(rng, p, mode)
    if rng.random() < 0.3:
        return inverse_hyperbolic_case(rng, p, mode)
    if rng.random() < 0.4:
        return trigonometric_case(rng, p, mode)
    op = rng.choice(["exp", "exp", "exp", "log", "log", "log", "pi", "ln2"])
    if op in ("pi", "ln2"):
        return f"{op} {p} {mode}", ("transcendental", op, None, p, mode)
    roll = rng.random()
    if op == "exp":
        if roll < 0.1:
            x = operand(rng)
        elif roll < 0.25:  # tiny: 1 + x decides
            x = fin(rng.random() < 0.5, mantissa(rng), -rng.randint(p + 4, p + 400) - 300)
        elif roll < 0.35:  # large: far exponents, and past the range
            x = fin(rng.random() < 0.5, mantissa(rng, 20), rng.randint(0, 50))
        else:
            x = fin(rng.random() < 0.5, mantissa(rng, rng.choice([1, 8, 53, 100])), rng.randint(-60, 4) - 50)
            x = fin(x[1], x[2], x[3] + 50 - x[2].bit_length() + rng.randint(-8, 4))
    else:
        if roll < 0.1:
            x = operand(rng)
        elif roll < 0.25:  # near 1
            x = fin(False, (1 << rng.randint(40, 300)) + rng.choice([1, -1]) * rng.randint(1, 1000), 0)
            x = fin(False, x[2], -(x[2].bit_length() - 1))
        else:
            x = fin(False, mantissa(rng, rng.choice([1, 8, 53, 100, 200])), rng.randint(-2000, 2000))
    return f"{op} {p} {mode} {text(x)}", ("transcendental", op, x, p, mode)


BALL_UNARY = ("sqrt", "exp", "log", "sin", "cos", "tan", "atan", "asin", "acos", "sinh", "cosh", "tanh", "asinh",
              "acosh", "atanh") + SPECIAL
BALL_BINARY = ("add", "sub", "mul", "div")


def dyadic(q):
    """A dyadic Fraction as (sign, mantissa, exponent) for mpmath."""
    den = q.denominator
    assert den & (den - 1) == 0
    return libmp.from_man_exp(q.numerator, -(den.bit_length() - 1))


def ball_operand(rng, f=None):
    """A midpoint and a radius of at most 32 bits: 0, far below the midpoint, or near its size."""
    bits = rng.choice([1, 8, 53, 100])
    neg = rng.random() < (0.1 if f in ("log", "sqrt", "acosh") else 0.5)
    shift = rng.randint(-6, 6)
    if f in ("asin", "acos", "atanh"):
        shift = rng.randint(-6, 0)
    elif f == "acosh":
        shift = rng.randint(1, 6)
    mid = zero(False) if rng.random() < 0.04 else fin(neg, mantissa(rng, bits), -bits + shift)
    roll = rng.random()
    if roll < 0.3:
        return mid, zero(False)
    lead = mid[2].bit_length() + mid[3] - 1 if mid[0] == "fin" else 0
    below = rng.randint(1, 120) if roll < 0.85 else rng.randint(-2, 3)
    return mid, fin(False, mantissa(rng, rng.choice([1, 8, 32])), lead - below - 32)


def ball_case(rng):
    p = precision(rng)
    if rng.random() < 0.3:
        f = rng.choice(BALL_BINARY)
        x, y = ball_operand(rng), ball_operand(rng)
        return f"ball {f} {p} {text(x[0])} {text(x[1])} {text(y[0])} {text(y[1])}", ("ball", f, p, x, y)
    f = rng.choice(BALL_UNARY)
    x = ball_operand(rng, f)
    return f"ball {f} {p} {text(x[0])} {text(x[1])}", ("ball", f, p, x, None)


def exact_value(v):
    return Fraction(0) if v[0] == "zero" else value(v)


def ball_indeterminate_allowed(f, p, x, y):
    """Whether the ball's operands meet a point outside the function's domain or a pole (with the radius's 32-bit
    rounding as slack), so that an indeterminate ball is the right answer."""
    m, r = exact_value(x[0]), exact_value(x[1])
    slack = Fraction(1, 2 ** 28)
    if f == "div":
        return abs(exact_value(y[0])) <= exact_value(y[1])
    if f == "sqrt":
        return m + r < 0
    if f == "log":
        return m - r <= 0
    if f in ("asin", "acos"):
        return abs(m) > 1 if r == 0 else abs(m) + r >= 1 - slack
    if f == "atanh":
        return abs(m) >= 1 if r == 0 else abs(m) + r >= 1 - slack
    if f == "acosh":
        return m < 1 or (r != 0 and m - r <= 1 + slack)
    if f in GAMMAS:  # a pole, 0 or a negative integer, within the reflection's slack
        if m - r > 0:
            return False
        nearest = min(round(m), 0)
        return abs(m - nearest) <= 2 * r + (1 + abs(nearest)) * Fraction(2) ** (8 - p)
    if f == "tan":
        if mpmath is None:
            return True
        mpmath.mp.prec = p + 200
        t = mpmath.mpf(m.numerator) / m.denominator
        pole = (mpmath.nint(t / mpmath.pi - mpmath.mpf(1) / 2) + mpmath.mpf(1) / 2) * mpmath.pi
        return abs(t - pole) <= mpmath.mpf(r.numerator) / r.denominator + mpmath.mpf(2) ** (-p + 12) * (1 + abs(t))
    return False


def in_domain(f, t):
    if f in GAMMAS and t <= 0 and t.denominator == 1:
        return False
    return not ((f in ("asin", "acos") and abs(t) > 1) or (f == "atanh" and abs(t) >= 1) or (f == "acosh" and t < 1)
                or (f == "log" and t <= 0) or (f == "sqrt" and t < 0))


def log_gamma_minimum(low, high):
    """The point where ln |Γ| is least in [low, high], the zero of ψ, when the interval holds one (ψ increases between
    the poles): a ball of ln |Γ| must hold its value, which no end shows. Empty otherwise."""
    if libmp is None or (low <= 0 and math.floor(high) >= low) or (low <= 0 and high >= 0):
        return []
    mpmath.mp.prec = 80
    a, b = mpmath.mpf(low.numerator) / low.denominator, mpmath.mpf(high.numerator) / high.denominator
    if not (mpmath.digamma(a) < 0 < mpmath.digamma(b)):
        return []
    for _ in range(70):  # bisection: ψ is increasing
        c = (a + b) / 2
        a, b = (c, b) if mpmath.digamma(c) < 0 else (a, c)
    sign, man, exp, _ = a._mpf_
    return [Fraction(-man if sign else man) * Fraction(2) ** exp]


def check_ball(expected, got):
    """The ball must hold f at the operands' corners, midpoints and some interior points (exact for the four
    operations, mpmath's bounds at 80 bits past the precision and the radius, a unit inward, for the functions);
    exact operands give a radius of at most two units of the midpoint's last place (tan excepted); indeterminate
    only where allowed."""
    _, f, p, x, y = expected
    if got == "indeterminate":
        return ball_indeterminate_allowed(f, p, x, y)
    if got.startswith("error"):
        return False
    mid_text, rad_text = got.split()
    mid, rad = parse_value(mid_text), parse_value(rad_text)
    M, R = exact_value(mid), exact_value(rad)
    if R < 0:
        return False
    m, r = exact_value(x[0]), exact_value(x[1])
    rng = random.Random(zlib.crc32(repr(got).encode()))  # not hash(): a str's changes with PYTHONHASHSEED
    def points(c, s):
        return [c - s, c, c + s] + ([c + s * Fraction(rng.randint(-2 ** 20, 2 ** 20), 2 ** 20)] if s else []) + \
            (log_gamma_minimum(c - s, c + s) if f == "lgamma" and s else [])
    exact_operands = r == 0
    if f in BALL_BINARY:
        n, s = exact_value(y[0]), exact_value(y[1])
        exact_operands = exact_operands and s == 0
        for a in points(m, r):
            for b in points(n, s):
                if f == "div" and b == 0:
                    return False
                v = {"add": a + b, "sub": a - b, "mul": a * b}[f] if f != "div" else a / b
                if abs(v - M) > R:
                    return False
    else:
        if libmp is None:
            return True
        for t in points(m, r):
            if not in_domain(f, t):
                if f == "sqrt":
                    continue
                return False
            # Enough bits to resolve the radius beside the point, and a unit of slack: mpmath's directed roundings are
            # not always correct (tanh of a tiny argument rounded down passes a unit below the argument).
            work = p + 80 + max(0, -floor_log2(abs(t)) if t else 0)
            if r and t:
                work += max(0, floor_log2(abs(t)) - floor_log2(r))
            for rnd in ("f", "c"):
                if f in ("lgamma", "digamma"):
                    m_, e_ = dyadic(t)[1:3]
                    edge = log_gamma_bounds(f, ("fin", t < 0, m_, e_), work)
                    # The ball must not exclude the value: its lower end at most the value's upper estimate, its
                    # upper end at least the lower one (near a zero, |value| below 2^(17 − work) (1 + t²)).
                    if edge is None:
                        width = Fraction(2) ** (17 - work) * (1 + t * t)
                        if (rnd == "f" and width < M - R) or (rnd == "c" and -width > M + R):
                            return False
                        continue
                    neg_, man_, exp_ = edge[1 if rnd == "f" else 0]
                    bound = Fraction(-man_ if neg_ else man_) * Fraction(2) ** exp_
                    if (rnd == "f" and bound < M - R) or (rnd == "c" and bound > M + R):
                        return False
                    continue
                v = getattr(libmp, "mpf_" + f)(dyadic(t), work, rnd)
                sign, man, exp, _ = v
                bound = Fraction(-man if sign else man) * (Fraction(2) ** exp) if man else Fraction(0)
                unit = Fraction(2) ** (exp + man.bit_length() - work) if man else Fraction(0)
                if f in SPECIAL:  # mpmath does not promise these directed roundings
                    unit *= 256
                bound += unit if rnd == "f" else -unit  # the ball must hold mpmath's interval, a unit narrower
                if (rnd == "f" and bound < M - R) or (rnd == "c" and bound > M + R):
                    return False
    if exact_operands and f != "tan" and M != 0:
        return R <= Fraction(2) ** (floor_log2(abs(M)) - p + 2)
    return True


def parse_value(t):
    if t in ("0", "-0"):
        return zero(t == "-0")
    m, _, e = t.partition(":")
    return fin(m.startswith("-"), abs(int(m)), int(e))


def random_double(rng):
    """A double of every kind: normal across the whole range, subnormal, near 1, near the overflow, 0, and the edges
    ±DBL_MIN and ±DBL_MAX themselves."""
    roll = rng.random()
    if roll < 0.1:
        return 0.0
    if roll < 0.14:
        return rng.choice([2.0 ** -1022, -(2.0 ** -1022), sys.float_info.max, -sys.float_info.max])
    if roll < 0.2:
        f = struct.unpack(">d", (rng.getrandbits(52) or 1).to_bytes(8, "big"))[0]  # subnormal
    elif roll < 0.3:
        f = 1.0 + rng.getrandbits(52) * 2.0 ** -52 * rng.choice([1, 2 ** -40])
    elif roll < 0.4:
        f = math.ldexp(1.0 + rng.getrandbits(52) * 2.0 ** -52, rng.randint(1000, 1023))
    elif roll < 0.55:
        f = math.ldexp(1.0 + rng.getrandbits(52) * 2.0 ** -52, rng.randint(-1022, -1000))
    else:
        f = math.ldexp(1.0 + rng.getrandbits(52) * 2.0 ** -52, rng.randint(-60, 60))
    return -f if rng.random() < 0.5 else f


def double_hex(f):
    return struct.pack(">d", f).hex()


def hex_double(t):
    return struct.unpack(">d", bytes.fromhex(t))[0]


def random_bounds(rng):
    """Ordered bounds: a single double, two near each other, two of any kind, or an infinite end."""
    a = random_double(rng)
    roll = rng.random()
    if roll < 0.25:
        b = a
    elif roll < 0.4:
        b = a + abs(a) * rng.choice([2.0 ** -50, 2.0 ** -20, 1.0]) if a != 0 else 2.0 ** -1000
    else:
        b = random_double(rng)
    a, b = min(a, b), max(a, b)
    if rng.random() < 0.05:
        a = -math.inf
    if rng.random() < 0.05:
        b = math.inf
    return a, b


def interior(rng, a, b):
    """Exact points of [a, b]: its finite ends and interior rationals."""
    lo = Fraction(a) if math.isfinite(a) else (Fraction(b) - 2 ** 1100 if math.isfinite(b) else Fraction(-(2 ** 1100)))
    hi = Fraction(b) if math.isfinite(b) else lo + 2 ** 1100
    points = [lo, hi] + [lo + (hi - lo) * Fraction(rng.randint(1, 999), 1000) for _ in range(2)]
    return points


def interval_case(rng):
    f = rng.choice(["add", "sub", "mul", "mul", "div", "div", "sqrt", "sqrt", "square", "abs"])
    a, b = random_bounds(rng)
    if f == "sqrt" and rng.random() < 0.7:
        a, b = abs(a) * rng.choice([1, -(2.0 ** -40)]), abs(b) + abs(a)
        a, b = min(a, b), max(a, b)
        a = 0.0 if a == math.inf else a
    line = f"interval {f} {double_hex(a)} {double_hex(b)}"
    c = d = None
    if f in ("add", "sub", "mul", "div"):
        c, d = random_bounds(rng)
        line += f" {double_hex(c)} {double_hex(d)}"
    return line, ("interval", f, a, b, c, d, [interior(rng, a, b), interior(rng, c, d) if c is not None else []])


def check_interval(expected, got):
    _, f, a, b, c, d, (xs, ys) = expected
    if f == "sqrt" and b <= -(2.0 ** -1022):
        return got == "error: domain"
    if f == "sqrt" and b < 0:  # a subnormal upper bound, entered as 0: the root of [a, 0]
        return got == f"{double_hex(0.0)} {double_hex(0.0)}"
    if got.startswith("error") or got.startswith("parse"):
        return False
    lo, hi = (hex_double(t) for t in got.split())
    if math.isnan(lo) or math.isnan(hi) or lo > hi or lo == math.inf or hi == -math.inf:
        return False
    if any(v != 0 and math.isfinite(v) and abs(v) < 2.0 ** -1022 for v in (lo, hi)):
        return False
    if f == "div" and c <= 0 <= d:
        return lo == -math.inf and hi == math.inf
    if f in ("sqrt", "square", "abs") and lo < 0:
        return False

    def holds(q):
        return (lo == -math.inf or Fraction(lo) <= q) and (hi == math.inf or q <= Fraction(hi))

    images = []
    for x in xs:
        if f == "sqrt":
            if x >= 0:  # √x lies in [lo, hi] when lo² ≤ x ≤ hi²
                if not ((lo <= 0 or Fraction(lo) ** 2 <= x) and (hi == math.inf or x <= Fraction(hi) ** 2)):
                    return False
        elif f == "square":
            images.append(x * x)
        elif f == "abs":
            images.append(abs(x))
        else:
            for y in ys:
                images.append({"add": x + y, "sub": x - y, "mul": x * y}.get(f) if f != "div" else x / y)
    if not all(holds(q) for q in images):
        return False
    # A single double in, a few ulps out: the width bounded when the answer is normal and finite.
    def plain(v):  # a double the interval holds exactly: not subnormal, not infinite
        return v == 0 or (math.isfinite(v) and abs(v) >= 2.0 ** -1022)

    single = a == b and plain(a) and (c is None or (c == d and plain(c)))
    if single and images and math.isfinite(lo) and math.isfinite(hi) and abs(images[0]) > 2.0 ** -1000:
        return Fraction(hi) - Fraction(lo) <= abs(images[0]) * Fraction(1, 2 ** 49)
    return True


def make_case(rng):
    if rng.random() < 0.08:
        return interval_case(rng)
    if rng.random() < 0.15:
        return ball_case(rng)
    if rng.random() < 0.25:
        return transcendental_case(rng, precision(rng), rng.choice(MODES))
    op = rng.choice(["add", "add", "sub", "mul", "mul", "div", "div", "sqrt", "sqrt", "round", "rat", "dec", "dec",
                     "str", "str", "todouble", "fromdouble", "toint", "cmp", "range"])
    p = precision(rng)
    mode = rng.choice(MODES)
    if op in ("add", "sub", "mul", "div"):
        x = operand(rng)
        if rng.random() < 0.15:  # far apart: b only as a sticky bit
            y = fin(rng.random() < 0.5, mantissa(rng), (x[3] if x[0] == "fin" else 0) - rng.randint(300, 4000))
        elif rng.random() < 0.15 and x[0] == "fin":  # an exact cancellation, or nearly
            y = negate(x) if op == "add" else x
            if rng.random() < 0.5:
                y = fin(y[1], y[2] + rng.choice([1, 2]), y[3])
        elif rng.random() < 0.15 and x[0] == "fin":  # nearly x, longer and lower: a deep cancellation
            shift = rng.randint(1, 400)
            delta = rng.getrandbits(rng.randint(1, shift)) or 1
            y = fin(x[1] != (op == "add"), (x[2] << shift) + rng.choice([1, -1]) * delta, x[3] - shift)
        elif rng.random() < 0.2:
            y = near_tie(rng, p)
        else:
            y = operand(rng)
        f = {"add": ref_add, "sub": lambda a, b, q, r: ref_add(a, negate(b), q, r), "mul": ref_mul, "div": ref_div}[op]
        expected = checked(f, x, y, p, mode)
        return f"{op} {p} {mode} {text(x)} {text(y)}", ("mp", op, p, mode, x, y, expected)
    if op in ("sqrt", "round"):
        x = near_tie(rng, p) if op == "round" and rng.random() < 0.5 else operand(rng)
        if op == "sqrt" and rng.random() < 0.2 and x[0] == "fin":  # perfect squares and their neighbours
            x = fin(False, x[2] * x[2] + rng.choice([0, 0, 1, -1]) or 1, 2 * x[3])
        expected = checked(ref_sqrt if op == "sqrt" else ref_round, x, p, mode)
        return f"{op} {p} {mode} {text(x)}", ("mp", op, p, mode, x, None, expected) if op == "sqrt" else expected
    if op == "rat":
        n = rng.randint(-(2 ** rng.choice([1, 10, 64, 200])), 2 ** rng.choice([1, 10, 64, 200]))
        d = rng.choice([1, 3, 10, 2 ** rng.randint(0, 80), rng.randint(1, 2 ** rng.choice([8, 64, 200]))])
        return f"rat {p} {mode} {n} {d}", checked(from_fraction, Fraction(n, d), p, mode)
    if op == "dec":
        return decimal_case(rng, p, mode)
    if op == "str":
        if rng.random() < 0.15:  # far out, through Ziv's loop: the text must read back as the value
            x = fin(rng.random() < 0.5, mantissa(rng, min(p, 64)), rng.choice([1, -1]) * rng.randint(10 ** 5, 10 ** 12))
            return f"str {p} 0 ne {text(x)}", ("readback", p, text(x))
        x = operand(rng, 1500)
        if x[0] == "fin" and x[2].bit_length() > p:
            x = ref_round(x, p, "ne")
        d = rng.choice([0, 0, 1, 2, 5, 17, 40])
        return f"str {p} {d} {mode} {text(x)}", ref_str(x, p, d, mode)
    if op == "todouble":
        x = operand(rng, 1100) if rng.random() < 0.7 else fin(rng.random() < 0.5, mantissa(rng), rng.randint(-1140, -1060))
        return f"todouble {text(x)}", ("double", ref_double(x))
    if op == "fromdouble":
        roll = rng.random()
        if roll < 0.2:
            bits = rng.getrandbits(52) | (rng.getrandbits(1) << 63)  # subnormal or zero
        elif roll < 0.3:
            bits = (0x7FF << 52) | (rng.getrandbits(52) if rng.random() < 0.5 else 0) | (rng.getrandbits(1) << 63)
        else:
            bits = rng.getrandbits(64)
        f = struct.unpack(">d", bits.to_bytes(8, "big"))[0]
        if math.isnan(f):
            expected = "nan"
        elif math.isinf(f):
            expected = "-inf" if f < 0 else "inf"
        elif f == 0:
            expected = "-0" if math.copysign(1, f) < 0 else "0"
        else:
            expected = checked(from_fraction, Fraction(f), p, mode)
        return f"fromdouble {p} {mode} {bits:016x}", expected
    if op == "toint":
        x = near_tie(rng, 4) if rng.random() < 0.4 else operand(rng, 80)
        return f"toint {mode} {text(x)}", ref_toint(x, mode)
    if op == "cmp":
        x = operand(rng)
        y = x if rng.random() < 0.2 else (negate(x) if rng.random() < 0.1 else operand(rng))
        return f"cmp {text(x)} {text(y)}", ref_cmp(x, y)
    # Exponents near ±2^61: a product past the range throws, one inside is exact.
    big = LIMIT - rng.randint(0, 10)
    x = fin(False, mantissa(rng, 8), big // 2)
    y = fin(rng.random() < 0.5, mantissa(rng, 8), big // 2 + rng.choice([-20, -9, -8, 20]))
    return f"mul {p} {mode} {text(x)} {text(y)}", checked(ref_mul, x, y, p, mode)


def decimal_case(rng, p, mode):
    sign = rng.choice(["", "", "-", "+"])
    if rng.random() < 0.08:
        word = rng.choice(["inf", "Infinity", "NaN", "INF"])
        expected = "nan" if word.lower() == "nan" else ("-inf" if sign == "-" else "inf")
        return f"dec {p} {mode} {sign}{word}", expected
    whole = str(rng.randint(0, 10 ** rng.choice([1, 3, 20, 60])))
    frac = str(rng.randint(0, 10 ** rng.choice([0, 1, 5, 30]))) if rng.random() < 0.6 else None
    far = rng.random() < 0.15
    e = rng.choice([10 ** 6, 10 ** 7, 123456789]) * rng.choice([1, -1]) if far else rng.randint(-400, 400)
    body = whole + ("." + frac if frac is not None else "")
    if rng.random() < 0.1:
        body = "." + (frac or "5")
    t = sign + body + (rng.choice(["e", "E"]) + str(e) if far or rng.random() < 0.7 else "")
    if far:
        return f"dec {p} {mode} {t}", ("roundtrip", p, mode, t)
    digits = body.replace(".", "")
    scale = len(body.split(".")[1]) if "." in body else 0
    exponent = int(t.split("e")[-1].split("E")[-1]) if ("e" in t or "E" in t) else 0
    x = Fraction(int(digits)) * Fraction(10) ** (exponent - scale)
    return f"dec {p} {mode} {t}", checked(from_fraction, -x if sign == "-" else x, p, mode, sign == "-")


def check(expected, got):
    if isinstance(expected, str):
        return expected == got
    if expected[0] == "mp":
        _, op, p, mode, x, y, value_text = expected
        return value_text == got and check_mpmath(op, p, mode, x, y, got)
    if expected[0] == "transcendental":
        reference = ref_transcendental(expected[1], expected[2], expected[3], expected[4])
        return reference is None or reference == got
    if expected[0] == "ball":
        return check_ball(expected, got)
    if expected[0] == "interval":
        return check_interval(expected, got)
    if expected[0] == "double":
        return expected[1] == got if expected[1] is not None else got[3:] != "0000000000000" and got[:3] in ("7ff", "fff")
    if expected[0] == "either":
        return got == expected[1]
    if expected[0] == "roundtrip":
        return True  # checked by the round trip in a second pass
    return True


def run(driver, lines):
    out = subprocess.run([driver], input="".join(line + "\n" for line in lines), capture_output=True, text=True,
                         timeout=600)
    return out.returncode, out.stdout.splitlines(), out.stderr


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--driver", required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--batch", type=int, default=500)
    args = parser.parse_args()
    if libmp is None and required():  # the exact reference stands alone, but CI compares with mpmath too
        missing("fuzz/real.py: mpmath is missing (pip install mpmath into .venv)")
    rng = random.Random(args.seed)
    done = 0
    while done < args.iterations:
        cases = [make_case(rng) for _ in range(min(args.batch, args.iterations - done))]
        try:
            status, answers, errors = run(args.driver, [line for line, _ in cases])
        except subprocess.TimeoutExpired:
            print(f"fuzz/real.py: the driver timed out (seed {args.seed}, cases {done}..{done + len(cases)})")
            return 1
        if status != 0 or len(answers) != len(cases):
            print(f"fuzz/real.py: the driver failed (status {status}, seed {args.seed}, cases from {done})")
            print(errors[-2000:])
            return 1
        # Far decimal exponents: the value written back (enough digits, to nearest) must read as the same value.
        trips = [(k, f"str {e[1]} 0 ne {got}") for k, ((_, e), got) in enumerate(zip(cases, answers))
                 if not isinstance(e, str) and e[0] == "roundtrip" and not got.startswith("error")]
        if trips:
            _, written, _ = run(args.driver, [line for _, line in trips])
            _, back, _ = run(args.driver, [f"dec {cases[k][1][1]} ne {w}" for (k, _), w in zip(trips, written)])
            for (k, _), w, b in zip(trips, written, back):
                if b != answers[k]:
                    print(f"fuzz/real.py: ROUND TRIP (seed {args.seed}, case {done + k}): {cases[k][0]} -> "
                          f"{answers[k]} -> {w} -> {b}")
                    return 1
        # Far decimal text written: read back at its precision, to nearest, it must be the value.
        reads = [(k, e) for k, ((_, e), got) in enumerate(zip(cases, answers)) if not isinstance(e, str) and e[0] == "readback"]
        if reads:
            _, back, _ = run(args.driver, [f"dec {e[1]} ne {answers[k]}" for k, e in reads])
            for (k, e), b in zip(reads, back):
                if b != e[2]:
                    print(f"fuzz/real.py: READ BACK (seed {args.seed}, case {done + k}): {cases[k][0]} -> {answers[k]} -> {b}")
                    return 1
        for k, ((line, expected), got) in enumerate(zip(cases, answers)):
            if not check(expected, got):
                print(f"fuzz/real.py: DISAGREEMENT (seed {args.seed}, case {done + k})")
                print(f"  case:     {line[:4000]}")
                print(f"  expected: {str(expected)[:4000]}")
                print(f"  got:      {got[:4000]}")
                return 1
        done += len(cases)
    print(f"fuzz/real.py: {done} cases agree (seed {args.seed}{', mpmath too' if libmp else ''})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
