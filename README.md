# AlgebraicAL

A header-only C++20 library for **exact and algebraic computation**: arbitrary-precision integers and rationals,
number theory, residues modulo `n`, finite fields GF(p) and GF(pᵏ), polynomials, exact linear algebra and correctly rounded
multiprecision floats with rigorous error balls.
Every algorithm is `constexpr`, so the same code runs during compilation and at run time. The library depends on
nothing but the C++ standard library. It is one of the Algorithmic Libraries of the
[SciForge](https://github.com/RECHE23/sciforge) ecosystem, beside [REAL](https://github.com/RECHE23/real-regex),
[NumericAL](https://github.com/RECHE23/NumericAL) and [LogicAL](https://github.com/RECHE23/LogicAL).

NumericAL computes approximately, in floating point; LogicAL decides and searches; AlgebraicAL computes exactly. It
works on concrete structures (an integer, a polynomial given by its coefficients) and knows nothing of expressions
or symbols: the tools built on top of it own those. [docs/design.md](docs/design.md) holds the contract: the layers,
the constexpr rules and the quality bar.

## Status

The layers `core`, `integer`, `rational`, `ntheory` and `real` are complete; `field`, `poly` and `matrix` have their
first parts (the table below). All are held to the ecosystem's bar (100 % coverage on every
dimension, Clang and GCC, sanitizers, MISRA-oriented analysis, comparative fuzzing against CPython's `int`,
`fractions.Fraction`, SymPy and mpmath). The Python binding, `scilang-algebraical`, exposes them on Python's `int` and
`Fraction`, and the floats and balls of `real` as `BigFloat` and `Ball`.

| Layer | Contents | State |
| --- | --- | --- |
| `core` | limbs, word arithmetic (Möller–Granlund division), `splitmix64`, `freeze` | done |
| `integer` | natural-number kernels on limb spans, the signed `integer`, GCD, roots, powers | done |
| `rational` | canonical fractions, conversions with `double`, continued fractions, best approximations | done |
| `ntheory` | primality (BPSW), factorisation (Pollard–Brent, ECM, SIQS), Jacobi, modular square roots, CRT, discrete logarithms, primitive roots, sieve | done; segmented sieves to come |
| `field` | Z/nZ and GF(p) (`zmod`), GF(p) and GF(pᵏ) fixed at compile time (`gf<P>`, `gfq<P, K>`) or chosen at run time (`fq`), square roots for any modulus, the `ring` and `field` concepts | done |
| `poly` | dense and sparse polynomials, GCD, factorisation, resultants, roots, Gröbner bases | dense univariate arithmetic, GCDs, resultants, factorisation over GF(p), Z and Q, roots, real roots isolated and enclosed in balls, real and complex algebraic numbers, complex roots, sparse polynomials in several variables with exact division, GCDs (Zippel), factorisation over Z, Q and GF(p) (Wang) and Gröbner bases (F4, FGLM, multimodular over Q) in |
| `matrix` | exact linear algebra, Hermite and Smith forms, LLL | dense matrices over Z, Q and GF(p), determinants (Bareiss, multimodular), rank, echelon forms, kernels, inverses, systems, characteristic polynomials, Hermite and Smith forms, LLL in |
| `real` | correctly rounded multiprecision floats, elementary and special functions, balls | `bigfloat` (the four operations, the square root, conversions), π, ln 2, `exp`, `log`, the trigonometric and hyperbolic functions and their inverses, Γ, `ln \|Γ\|`, ψ, `erf`, `erfc`, midpoint-radius balls, intervals of two doubles; done |

## Quick start

```cpp
#include <algebraical/algebraical.hpp>
#include <cstdio>

using algebraical::integer;

// 2^89 - 1 is prime: by Fermat's little theorem, 3^(p - 1) ≡ 1 (mod p). Checked by the compiler.
static_assert(algebraical::pow_mod(3, (integer {1} << 89) - 2, (integer {1} << 89) - 1) == 1);

int main()
{
  const integer a {"123456789012345678901234567890123456789"};
  const integer b {algebraical::factorial(30)};
  const auto [q, r] {algebraical::div_rem(a, b, algebraical::rounding::floor)};
  const algebraical::bezout e {algebraical::gcdext(a, b)};    // e.s · a + e.t · b = e.gcd
  std::printf("%s = %s · 30! + %s\n", a.to_string().c_str(), q.to_string().c_str(), r.to_string().c_str());
  std::printf("gcd = %s, isqrt(a) = %s\n", e.gcd.to_string().c_str(), algebraical::isqrt(a).to_string(16).c_str());
}
```

A value computed during compilation can be carried into the program without heap memory:

```cpp
constexpr auto f100 = algebraical::freeze_integer<[] { return algebraical::factorial(100); }>();
const algebraical::integer x {f100.value()};
```

## The integer layer

- **`algebraical::integer`**: a sign and a normalised magnitude of 64-bit limbs. It converts implicitly from the
  built-in integer types and has their operators. `/` and `%` truncate, as in C++; `div_rem` also rounds by floor,
  ceiling or the Euclidean rule. `>>` floors, and `&`, `|`, `^` and `~` act on the infinite two's complement, as in
  Python and GMP. It converts from and to text in bases 2 to 36, from and to the built-in integers (`fits<T>`,
  `to<T>`), and from and to `double`, correctly rounded.
- **Functions:** `pow`, `pow_mod` (Montgomery's form for an odd modulus up to 28 limbs, fixed windows; negative
  exponents through the inverse), `gcd` (Lehmer, then half-GCD past 700 limbs), `gcdext` (likewise past 200 limbs,
  Euclid's coefficients either way), `lcm`, `mod_inverse`, `isqrt`, `isqrt_rem`, `iroot`, `is_perfect_square`,
  `factorial`, `binomial`.
- **`algebraical::natural`**: the kernels on spans of limbs that the higher layers share, as GMP's `mpn`. They are
  addition and subtraction with carry, products by a limb, schoolbook, Karatsuba, Toom-3, Toom-4 and
  Schönhage–Strassen (FFT, past 12000 limbs) multiplication and squaring, Hensel's exact division, shifts, and
  division by a limb or by a span (Knuth's algorithm D with a 3-by-2 reciprocal estimate, and division by halves,
  whose cost is a product's, past 32 limbs).
- **Errors** are exceptions: `algebraical::division_by_zero` (a `std::domain_error`) for a division by zero,
  `std::domain_error` for a root of a negative number, `std::invalid_argument` for malformed text,
  `std::out_of_range` for a value that does not fit its target type, `std::length_error` for a result too large for
  a `std::vector`.
  Reached during compilation, an exception is a compile error carrying its message.

Products, divisions, conversions to and from text, the GCD and the extended GCD are subquadratic, and quasi-linear
past 12000 limbs, where the product runs on Schönhage–Strassen's FFT. An `integer` holds two limbs inside the object,
so values below 2^128 allocate nothing. Each algorithm sits behind a threshold that a benchmark sets.
[BENCHMARKS.md](https://github.com/RECHE23/AlgebraicAL/blob/main/BENCHMARKS.md) records where the layer stands against CPython's `int`.

## The rational layer

- **`algebraical::rational`**: a canonical fraction (coprime terms, positive denominator), so `==` compares terms.
  It converts implicitly from the built-in integers and `integer`; `rational(n, d)` reduces and throws
  `std::domain_error` on a zero denominator. Text is `a/b` in bases 2 to 36, or decimal notation in base 10
  (`-1.25`, `6.02e23`). `from_double` is exact; `to_double` is correctly rounded, ties to even.
- **Functions:** `abs`, `pow` (negative exponents too), `floor`, `ceil`, `trunc`, `round` (ties to even),
  `continued_fraction`, `from_continued_fraction`, `convergents`, `limit_denominator` (as Python's) and
  `simplest_between` (the rational of smallest denominator in a closed interval).

```cpp
using algebraical::rational;
static_assert(algebraical::limit_denominator(rational::from_double(3.141592653589793), 1000) == rational(355, 113));
static_assert(rational {"0.1"} + rational(1, 5) == rational(3, 10));
```

## The number-theory layer

In `algebraical::ntheory`:

- **Primes:** `is_prime` (trial division, then Miller–Rabin with a deterministic set of bases below 2^64, done on one
  limb, and Baillie–PSW above), `next_prime`, `prev_prime`, `primes_up_to` (sieve of Eratosthenes).
- **Symbols:** `jacobi`, `kronecker`.
- **Factorisation:** `factor` (trial division below 1000, perfect powers, Pollard's rho in Brent's form on one limb,
  then past one limb the self-initialising quadratic sieve up to 290 bits — about 0.17 s at 41 digits and 9 s at 65
  digits — with an elliptic-curve pretest from 165 bits for smaller factors and Lenstra's ECM alone past 290 bits: on
  average 0.1 s for a factor of 15 digits, 1.5 s for 20, 10 s for 25), `perfect_power`, `totient`, `moebius`,
  `divisors`.
- **Modular:** `sqrt_mod` (Tonelli–Shanks modulo a prime), `crt` (any moduli, coprime or not).
- **The multiplicative group modulo `n`:** `multiplicative_order`, `is_primitive_root`, `primitive_root` (the least),
  `discrete_log` (the least `x` with `base^x ≡ a (mod n)`, for any modulus and any base: the CRT over the prime powers
  of `n`, Pohlig–Hellman over the primes of the base's order, baby steps and giant steps for each digit, Pollard's rho
  past 2^32; its time the square root of the largest such prime).

```cpp
namespace nt = algebraical::ntheory;
static_assert(nt::is_prime((algebraical::integer {1} << 61U) - 1));
static_assert(nt::factor(algebraical::integer {600851475143}).back().prime == 6857);
```

## The field layer

In `algebraical`:

- **`algebraical::zmod`**: a residue modulo any positive `n`, its value in `[0, n)`: an element of `Z/nZ`, of the
  field `GF(p)` when `n` is prime. It carries its modulus, so it reads as a number (`x * y + 1`, `x / y`, `x == 3`);
  residues of two moduli in one operation throw `std::domain_error`, as does division by a non-unit. It is made from
  an integer or a rational (the numerator times the denominator's inverse).
- **Functions:** `inverse`, `pow` (in Montgomery's form for an odd modulus; negative exponents power the inverse),
  `sqrt` for any modulus (Tonelli–Shanks modulo each prime, Hensel's lifting to its power, the 2-adic case bit by bit,
  values sharing primes with `n` too, then the CRT: the smaller root modulo a prime, a root in `[0, n/2]` otherwise),
  `order`, `is_primitive_root`, `log` (the least exponent, as `discrete_log`).
- **`algebraical::gf<P>`**: the prime field `GF(P)` for a prime `P` below 2^64 fixed at compile time (checked prime
  during compilation), an element held in one word. Its ring's context is empty: a polynomial or a matrix over it
  stores and compares no modulus, and a product is one double-word product and one division by the reciprocal of `P`.
  The same operators and functions as `zmod` (`inverse`, `pow`, `sqrt`, `order`, `is_primitive_root`, `log`), and
  `polynomial<gf<P>>` factors, finds roots and tests irreducibility as `polynomial<zmod>` does. A 200 × 200
  determinant over `GF(2^61 − 1)`: 23 ms, against 96 ms with `zmod`.

  ```cpp
  using F = algebraical::gf<(1ULL << 61) - 1>;
  static_assert(inverse(F {2}) * F {2} == F {1});
  const algebraical::matrix<F> a {{1, 2}, {3, 4}};      // determinant(a) == F {-2}
  ```
- **`algebraical::gfq<P, K>`**: the finite field `GF(P^K) = GF(P)[a] / (f(a))`, its element `K` words in the basis
  `1, a, …, a^(K − 1)` held in an array (no allocation), its ring's context empty. `f` is a template argument, checked
  irreducible during compilation (Rabin's test); by default the least monic irreducible polynomial of degree `K`
  (over GF(2) in degree 8, AES's `x^8 + x^4 + x^3 + x + 1`), found during compilation. The ring operators, `/`,
  `inverse` (extended Euclid over GF(P)), `pow`, `frobenius`, `trace` and `norm` into `gf<P>`; built from integers,
  from coefficients (`from_coefficients`) or from `generator()`, `a`; text as a polynomial in `a`. Polynomials and
  matrices over it work as over any field.

  ```cpp
  using F256 = algebraical::gfq<2, 8>;
  const F256 a {F256::generator()};
  static_assert(pow(a + F256 {1}, algebraical::integer {255}) == F256 {1});   // a + 1 generates GF(256)*
  ```
- **`algebraical::fq`**: the same field chosen at run time, over an `fq_field` (`GF(p^k)` from `p` and `k`, the least
  irreducible modulus, or from a given modulus, checked); each element carries its field, as a `zmod` its modulus.

  ```cpp
  const algebraical::fq_field f9 {algebraical::integer {3}, 2};   // GF(3)[a] / (a^2 + 1)
  const algebraical::fq       a  {algebraical::fq::generator(f9)};
  // (a * a).to_string() == "2", pow(a, algebraical::integer {4}) == algebraical::fq {algebraical::integer {1}, f9}
  ```

```cpp
using algebraical::zmod;
static_assert(pow(*sqrt(zmod(121, 504)), 2) == 121);
static_assert(zmod(algebraical::rational(1, 3), 7) == 5);
```

## The polynomial layer

In `algebraical`:

- **`algebraical::polynomial<R>`**: a dense polynomial in one variable over the integers, the rationals or the
  residues modulo `n` (`R` any type that models the `algebraical::ring` concept), its coefficients from the constant
  up. It keeps its ring's context (the modulus), so even zero knows its ring; operands over two rings throw
  `std::domain_error`. The ring operators, evaluation (`p(x)`), text (`3*x^2 - x + 1`); products of more than a few
  coefficients go through Kronecker's substitution, as one product of two integers (Toom–Cook, FFT).
- **Functions:** `div_rem`, `/` and `%` over a field (over the residues, by a divisor whose leading coefficient is a
  unit), `pseudo_div_rem` over any ring, `derivative`, `compose`, `content`, `primitive_part`, `monic`, `gcd` (over Z
  the subresultant sequence, from degree 8 Brown's multimodular method, exact: degree 200 in 2 ms, 180 times faster;
  through Z over Q; Euclid's over the residues), `gcdext`, `resultant` and `discriminant` (over Z the subresultant
  sequence, from degree 8 the multimodular resultant, 8 times faster at degree 100).
- **Factorisation:** `square_free_decomposition` (Yun's algorithm; over GF(p), the multiplicities that `p` divides
  through `p`-th roots), `factor` over GF(p) (distinct-degree, then Cantor and Zassenhaus's equal-degree splitting),
  over Z (modulo a prime, Hensel's lifting, then Zassenhaus's recombination, or van Hoeij's by LLL from ten modular
  factors on: the degree-64 Swinnerton-Dyer polynomial in 2 s) and over Q, and `is_irreducible` over GF(p).
  Each gives a unit and the factors with their multiplicities, in a fixed order.
- **Roots:** `roots` over GF(p) (each square-free part's linear factors, split out of `gcd(f, x^p − x)`, without
  factoring the rest) and the rational roots of a polynomial over Z or Q, each with its multiplicity, increasing.
- **Real roots:** `real_root_intervals` isolates the real roots of a polynomial over Z or Q in disjoint intervals
  with dyadic ends (continued fractions and Descartes's rule of signs, each square-free part apart), and `real_roots`
  encloses each in a `real::ball` of a chosen precision, with more bits where roots lie closer than it resolves.
- **Complex roots:** `complex_roots` encloses every root of a polynomial over Z or Q in a `real::complex_ball` (a
  rectangle of two balls) of a chosen precision, with its multiplicity: the real ones from `real_roots`, the others
  found by Aberth's iteration and proven by inclusion disks, the working precision doubling until they part.
- **Several variables:** `mpolynomial`, sparse over Z, Q and Z/nZ in the `lex`, `grlex` or `grevlex` order: sums by
  merging, products in a dense array when the exponents' box is small and otherwise by Johnson's heap on monomials
  packed in one word, powers, evaluation, substitution, derivatives and the coefficients in one variable; exact
  division by Monagan and Pearce's heap, GCDs (over Z by Zippel's sparse modular method), and reduced Gröbner bases
  over Q and Z/pZ (Buchberger with Gebauer and Möller's criteria; F4 modulo a word prime in graded orders, and over
  Q by the multimodular method on F4's bases, its result proven; lex by FGLM's change of order for zero-dimensional
  ideals) with
  normal forms, and the factorisation into
  irreducibles over Z, Q and GF(p) (Wang's lifting of a univariate image's factors). Fateman's product `f·(f + 1)`,
  `f = (1 + x + y + z + t)^15`, takes 0.32 s (SymPy 4.9 s); cyclic-5's Gröbner basis over Q 13 ms (SymPy 0.35 s).
- **Real algebraic numbers:** `real_algebraic`, a rational or an irrational root of an irreducible integer polynomial
  held by an isolating interval: the real roots of a polynomial as such numbers, exact comparison, the four
  operations (by resultants), integer and rational powers, real `n`-th roots, and conversions to a ball, a `double`
  and text.
- **Complex algebraic numbers:** `complex_algebraic`, a root of an irreducible integer polynomial named by its index
  among the complex roots: the complex roots of a polynomial as such numbers, exact equality, the four operations,
  the conjugate, integer powers, the real and imaginary parts as `real_algebraic`, and conversions to a complex ball
  and text.

```cpp
using ipoly = algebraical::polynomial<algebraical::integer>;
static_assert(gcd(ipoly {-6, 11, -6, 1}, ipoly {2, -3, 1}) == ipoly {2, -3, 1});  // (x − 1)(x − 2)
static_assert(discriminant(ipoly {1, 1, 0, 1}) == -31);                        // x³ + x + 1

const auto f {factor(ipoly {-1, 0, 0, 0, 1})};  // x⁴ − 1: unit 1, factors x − 1, x + 1, x² + 1
```

## The matrix layer

- **`algebraical::matrix<R>`**: a dense matrix over the integers, the rationals or the residues modulo `n`, its
  entries row by row with the ring's context (the modulus); construction from rows (`{{1, 2}, {3, 4}}`), from
  integers, identities; entries, the transpose, text, and the ring operators. Shapes that do not fit throw
  `std::invalid_argument`, entries of two rings `std::domain_error`.
- **Over Z:** `determinant` and `rank` by Bareiss's fraction-free elimination, every intermediate entry a minor;
  from order 16 the determinant is multimodular (modulo primes below 2^62, joined by the CRT up to Hadamard's
  bound, exact): 200 × 200 with 64-bit entries in 1.2 s, 30 times Bareiss's speed.
- **Over a field (Q, GF(p)):** `rref` (the reduced row echelon form and its pivot columns), `rank`, `determinant`,
  `kernel` (a basis as columns), `inverse` and `solve` (`A · X = B`). Modulo a composite they work until a pivot is
  not a unit, which throws. `trace` and `characteristic_polynomial` (Berkowitz's algorithm, which divides nowhere)
  over every ring; over Z from order 12 the multimodular polynomial (Hessenberg's form modulo word-sized primes,
  exact): 80 × 80 with 8-bit entries in 19 ms, 25 times Berkowitz's speed; over Q that of the matrix with its
  denominators cleared (30 × 30 in 1.2 ms, 280 times faster).
- **Lattices over Z:** `hermite_form` (the row Hermite normal form, unique for a row lattice; modular from 8
  columns at full column rank, Domich, Kannan and Trotter's method, so its entries stay below a minor) and
  `hermite_with_transform` (with the unimodular `U`, `U · A = H`), `smith_form` (the invariant factors on the
  diagonal), and `lll` / `lll_with_transform`: Lenstra, Lenstra and Lovász's reduction in exact integer arithmetic
  (Cohen's integral algorithm), the same basis as the textbook algorithm on fractions for any `δ` in `(1/4, 1)`;
  `lll_floating` / `lll_floating_with_transform`: a basis with the same guarantees, checked exactly, but not the
  textbook's, a floating-point pass (L², in 63-bit software floats, so the same result on every target) doing most
  of the work, up to twice as fast on dense lattices with large entries.

```cpp
using imatrix = algebraical::matrix<algebraical::integer>;
static_assert(determinant(imatrix {{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}}) == 4);
static_assert(rank(imatrix {{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}) == 2);
static_assert(lll(imatrix {{1, 0, 0, 1345}, {0, 1, 0, 35}, {0, 0, 1, 154}}) ==
              imatrix {{0, 9, -2, 7}, {1, 1, -9, -6}, {1, -3, -8, 8}});
```

## The real layer

- **`algebraical::real::bigfloat`**: a binary floating-point number `±m · 2^e` with its own precision (1 to 2^31 − 1
  bits) and the values of IEEE 754 (NaN, ±∞, ±0). `add`, `sub`, `mul`, `div`, `sqrt` and `round` take the result's
  precision and one of six rounding modes (`nearest_even`, `nearest_away`, `toward_zero`, `toward_positive`,
  `toward_negative`, `away_from_zero`) and are correctly rounded: the exact result rounded once, as MPFR does. The
  operators round to nearest at the larger precision. Exponents reach ±2^61 (past it, `std::range_error`).
- **Conversions:** from and to `integer` and `rational` (exact, or rounded in any mode), `double` (both ways, the
  subnormals and the signed zeros kept), and decimal text: `from_string` correctly rounded however far the exponent
  (Ziv's loop past a million digits), `to_string` with as many digits as a round trip needs, or as asked.
- **Elementary functions** (`real/functions.hpp`): `pi`, `log_two`, `exp`, `log`, `sin`, `cos`, `tan`, `asin`,
  `acos`, `atan`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh` and `atanh`, correctly rounded in every mode: proven brackets (Chudnovsky's series by binary splitting, series in fixed point
  rounded toward each bound, the reduction modulo π/2 with π to as many bits as the argument needs) refined by Ziv's
  loop until both bounds round alike. Up to three times slower than mpmath at 10 000 bits for now (π and `atanh`
  faster).
- **Special functions** (`real/special.hpp`): `gamma`, `lgamma` (`ln |Γ|`, which never overflows), `digamma`, `erf`
  and `erfc`, correctly rounded in every mode, and their balls. Γ by Stirling's series (Bernoulli numbers from the integer tangent numbers) after a shift `x + m`, with the
  reflection far below 0 and `(n − 1)!` exactly at small integers; `erf` by Kummer's series of positive terms; `erfc`
  free of the cancellation of `1 − erf` (the difference at a precision past it, or the asymptotic series). Against
  mpmath: Γ 3.6 ms against 4.9 ms at 1000 bits and 0.15 s against 3.5 s at 4096, but 170 µs against 10 µs at 53
  bits, where mpmath has cached tables; `lgamma` and ψ alike (5.4 and 5.0 ms against 5.4 and 4.1 ms at 1000 bits,
  0.16 s against 3.7 and 1.6 s at 4096); `erf` and `erfc` on par.
- **Balls** (`real/ball.hpp`): `ball`, a `bigfloat` midpoint and a 32-bit radius rounded upward, `[m ± r]`, which
  holds every real within `r` of `m`. The four operations, `sqrt` and the elementary functions return a ball that
  holds the image of every point of their operands' balls (the midpoint's rounding error plus the radii propagated
  by a bound of the derivative), so an error bound travels with a computation; a ball that meets a pole or leaves a
  domain gives an indeterminate one. `contains` and `overlaps` are decided exactly.
- **Intervals** (`real/interval.hpp`, included on its own): `interval`, two `double`s `[lower, upper]`, a fast enclosure
  for bounds within the `double` range: `+ − × ÷`, `sqrt` (a lower bound left slightly negative taken as 0), `square`,
  `abs` and `hull`, each bound moved one ulp outward after the hardware's operation, so that the result holds in every
  rounding mode; a divisor holding 0 gives the whole line, an overflow an infinite bound, and no bound is ever NaN or
  subnormal, which keeps them right when a library built with `-ffast-math` flushes subnormals to zero
  (`subnormals_flushed()` tells). Conversions from `double` (exact), `rational` and `ball`, and to `ball`; the
  operations `constexpr`. The header refuses the x87's wider evaluation and, as the whole library does, `-ffast-math`,
  `/fp:fast` and GCC's `-funsafe-math-optimizations` and `-freciprocal-math`; under Clang, where no macro reveals the
  last two, they are not supported. Per operation (GCC 15 -O2, x86-64): 4.0 ns for a sum, 14 ns for a product, 25 ns for
  a quotient and 40 ns for a square root, against 0.25, 0.74, 1.9 and 4.4 µs for balls of 128 bits (`make bench`,
  `bench_real`). Where cancellation widens the bounds too far, the caller turns to a ball: an interval is never wrong,
  only wide.

```cpp
using algebraical::real::bigfloat;
using algebraical::real::rounding_mode;
static_assert(bigfloat::from_string("0.1") == bigfloat {0.1});
static_assert(sqrt(bigfloat {algebraical::integer {2}}, 100).to_string(32) == "1.4142135623730950488016887242092e0");
static_assert(div(bigfloat {algebraical::integer {1}}, bigfloat {algebraical::integer {3}}, 8,
                  rounding_mode::toward_positive).to_string() == "3.34e-1");
static_assert(algebraical::real::pi() == bigfloat {3.141592653589793});

using algebraical::real::ball;
constexpr ball third {algebraical::rational(1, 3), 64};
static_assert((third + third + third).contains(bigfloat {algebraical::integer {1}}));

using algebraical::real::interval;               // #include <algebraical/real/interval.hpp>
static_assert(sqrt(interval {2.0}).contains(1.4142135623730951) && sqrt(interval {2.0}).width() < 1e-15);
static_assert((interval {1.0} / interval {-1.0, 1.0}).is_entire());
```

## Using it

Python (3.11 and later, one abi3 wheel per platform, free-threaded wheels for 3.14t and 3.15t), on Python's own `int`
and `fractions.Fraction`:

```python
from algebraical import integer, matrix, mpoly, ntheory, poly, rational

ntheory.factor(2**64 + 1)                      # {274177: 1, 67280421310721: 1}
ntheory.is_prime(2**127 - 1)                   # True
ntheory.crt([2, 3, 2], [3, 5, 7])              # (23, 105)
ntheory.discrete_log(13, 3, 998244353)         # 834170439, the least x with 3^x ≡ 13
rational.limit_denominator(3.141592653589793, 1000)   # Fraction(355, 113)
integer.iroot(10**100, 7)                      # 193069772888325
poly.factor([-1, 0, 0, 0, 1])                  # (1, [([-1, 1], 1), ([1, 1], 1), ([1, 0, 1], 1)]): x⁴ − 1
poly.roots([-4, 8, -5, 1], modulus=5)          # [(1, 1), (2, 2)]: (x − 1)(x − 2)² modulo 5
poly.real_roots([-2, 0, 1], 64)                # ±√2, each in a Ball of 64 bits, with its multiplicity
poly.complex_roots([-2, 0, 0, 1], 64)          # ∛2 and ∛2·e^(±2πi/3), each as (real Ball, imaginary Ball, 1)
mpoly.mul({(1, 0): 1, (0, 1): 1}, {(1, 0): 1, (0, 1): -1})   # {(2, 0): 1, (0, 2): -1}: (x + y)(x − y)
mpoly.gcd({(2, 0): 1, (0, 2): -1}, {(2, 0): 1, (1, 1): 2, (0, 2): 1})   # {(1, 0): 1, (0, 1): 1}: x + y
mpoly.groebner([{(2, 0): 1, (0, 2): 1, (0, 0): -1}, {(1, 0): 1, (0, 1): -1}], order="lex")  # x − y, y² − 1/2
mpoly.factor({(2, 0): 2, (0, 2): -2})   # (2, [({(1, 0): 1, (0, 1): 1}, 1), ({(1, 0): 1, (0, 1): -1}, 1)]): 2(x + y)(x − y)
mpoly.factor({(3, 0): 1, (0, 3): 1}, 3)   # (1, [({(1, 0): 1, (0, 1): 1}, 3)]): x³ + y³ = (x + y)³ over GF(3)
matrix.det([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])   # 4
matrix.solve([[2, 1], [1, 3]], [1, 2])         # [Fraction(1, 5), Fraction(3, 5)]
matrix.lll([[1, 0, 0, 1345], [0, 1, 0, 35], [0, 0, 1, 154]])   # [[0, 9, -2, 7], [1, 1, -9, -6], [1, -3, -8, 8]]
```

`algebraical.poly` takes a polynomial as its coefficients from the constant up; the ring is the residues when
`modulus=` is given, else the rationals when a coefficient is a non-integer `Fraction`, else the integers.
`algebraical.matrix` takes a matrix as a list of rows and chooses its ring the same way, the rationals whenever the
function needs a field (`rref`, `kernel`, `inverse`, `solve`).

`algebraical.real` holds `BigFloat`, a binary float of a precision of its own correctly rounded in six modes, and
`Ball`, a midpoint-radius ball whose arithmetic and functions carry a proven error bound:

```python
from fractions import Fraction
from algebraical.real import Ball, BigFloat, exp, pi

pi(100)                                       # BigFloat('3.1415926535897932384626433832793e0', precision=100)
exp(BigFloat(1), 60, "toward_negative")       # e rounded down to 60 bits
third = Ball(Fraction(1, 3), precision=64)
(third + third + third).contains(1)           # True: 1 lies in the ball
```

`algebraical.algebraic` holds `RealAlgebraic`, exact real algebraic numbers:

```python
from fractions import Fraction
from algebraical.algebraic import RealAlgebraic

two, three = RealAlgebraic.roots([-2, 0, 1])[1], RealAlgebraic.roots([-3, 0, 1])[1]   # √2, √3
(two + three).minimal_polynomial              # [1, 0, -10, 0, 1]
(two + three) * (three - two) == 1            # True
(RealAlgebraic(2) ** Fraction(1, 3)).minimal_polynomial   # [-2, 0, 0, 1], ∛2

from algebraical.algebraic import ComplexAlgebraic
i = ComplexAlgebraic.i()
(1 + i) ** 8 == 16                            # True
str(ComplexAlgebraic.roots([1, 1, 1])[1])     # '-1/2 + 8.6602540378443865e-1i', a cube root of unity
```

`factor`, `is_prime` on large numbers, polynomial factorisations and the other long computations run without the
GIL. The package also carries the headers: `algebraical.get_include()` is the directory to add to a C++ include path.

C++: add `include/` to the include path, or, after `cmake --install`:

```cmake
find_package(algebraical CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE algebraical::algebraical) # C++20
```

`add_subdirectory` and `FetchContent` give the same target.

## Development

The library needs only a C++20 compiler; CI builds and tests it with GCC 14, Clang 18 and 21, and the MSVC of Visual
Studio 2022. Every header, even included alone, refuses an older standard with one message, and
`<algebraical/version.hpp>` gives the version as macros (`ALGEBRAICAL_VERSION_STRING`, `ALGEBRAICAL_VERSION_NUMBER`…).
The tests, benchmarks and lint tooling need [SciForge](https://github.com/RECHE23/sciforge) checked out as a sibling
(`../sciforge`). `make help` lists the targets; `make check-commit` and `make check-push` run the verification tiers.
See [CONTRIBUTING.md](https://github.com/RECHE23/AlgebraicAL/blob/main/CONTRIBUTING.md).

## License

MIT; see [LICENSE](https://github.com/RECHE23/AlgebraicAL/blob/main/LICENSE).
