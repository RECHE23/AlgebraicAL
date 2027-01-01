# Changelog

All notable changes to AlgebraicAL. Versions are calendar-based (`YYYY.M.PATCH`, the patch resetting each month; PEP
440 drops leading zeros). The project holds SciForge's quality bar (its `CONVENTIONS.md`): 100 % coverage of
`include/` on every dimension, Clang and GCC, sanitizers, MISRA-oriented analysis, and comparative fuzzing against an
oracle per layer. A change that can break code is listed under **Breaking** and held for a month's first release.

## Unreleased

### Breaking

- **Three refusals published in December under Fixed, named here because they can break code.** Each turns an input
  that used to return into an exception, where the answer could be wrong or take very long; inputs whose answers
  were right are refused as well:
  - 2026.12.21: `gcd` and `groebner_basis` in several variables over `Z/nZ` throw `std::domain_error` (Python:
    `ValueError`) unless `n` is prime or 1. A composite `n` could give wrong GCDs silently (1 for 2 and 4 modulo 6),
    and calls that were right before (the GCD of `x + 1` and `x + 1` modulo 6) are refused too;
  - 2026.12.21: in Python, `ComplexAlgebraic.from_index` raises `ValueError` for a reducible polynomial, where
    `x^2 - 1` gave a number that printed `-1` and was unequal to `-1` (C++'s `complex_algebraic::from_index` still
    takes the polynomial as irreducible, unchecked);
  - 2026.12.22: `mpoly.factor` over a field too small for any point to serve throws `std::length_error` (Python:
    `OverflowError`) when Kronecker's substitution would pass degree `2^20`, where it factored a univariate
    polynomial of that degree, which could take very long, deaf to Ctrl-C.
- **The library refuses `-ffast-math`, `-ffinite-math-only` and `/fp:fast`**, in every header, each included alone too
  (`core/config.hpp`, which the core includes): they let the compiler reassociate and contract `double` operations and
  assume no infinity or NaN, under which a bound, a conversion from a `double` or a test of NaN can come out wrong
  unseen. A build that passes one of them now stops with `#error`; drop the flag, or confine it to translation units
  that do not include AlgebraicAL. Under GCC the parts of `-ffast-math` that its macros reveal are refused too:
  `-funsafe-math-optimizations`, `-fassociative-math`, `-freciprocal-math`, `-fno-signed-zeros`, and so `-ffast-math
  -fno-finite-math-only`. Not caught, and not supported: those parts under Clang, which reveals none of them, and a
  program linked with `-ffast-math`, which flushes subnormals to zero at start-up, around translation units compiled
  without it. Intel's `icpx` defaults to fast arithmetic: pass it `-fp-model=precise`. `make fast-math-check` proves the
  refusal for each header under each compiler.

### Added

- **`<algebraical/version.hpp>`** (included by `<algebraical/algebraical.hpp>`): the version as macros a consumer can
  test with `#if` (`ALGEBRAICAL_VERSION_MAJOR`, `_MINOR`, `_PATCH`, `_NUMBER`, `_STRING`). Under a standard older than
  C++20 every header, even included alone (`<algebraical/poly/poly.hpp>`, say), stops first on one message, "AlgebraicAL
  needs C++20 or later", where a layer's header gave only the compiler's errors on the C++20 code; `make cxx17-check`
  proves it for each header under each compiler. `make release-bump` writes it and `make version-check` compares it with
  pyproject.toml. The README names the compilers CI tests (GCC 14, Clang 18 and 21, MSVC of Visual Studio 2022), not
  older ones it never built with.
- **`real::interval`, an enclosure of two `double`s** (`real/interval.hpp`), for error bounds that fit the `double`
  range, 55 to 110 times cheaper than a ball of 128 bits: `+ − × ÷` (4.0, 14, 25 ns), `sqrt` (40 ns), `square`, `abs`,
  `hull`; each bound moved one ulp outward, right in every rounding mode; the whole line for a divisor holding 0;
  never a NaN nor a subnormal bound, so that the flush-to-zero modes a library built with `-ffast-math` may set leave
  it right (`subnormals_flushed()` tells); exact from `double`, outward from `rational` and `ball`, to `ball`;
  `constexpr`. The header refuses to compile under `-ffast-math`, `/fp:fast` or the x87's wider evaluation. Checked
  against exact rationals by `fuzz/real.py` (300 000 interval cases, a third of them at the ends of the `double`
  range), and with the processor's flush-to-zero and denormals-are-zero modes set in a test.

### Fixed

- **Wrong answer, on 32-bit builds only: GCDs, factorisations and a real function's enclosure with an exponent from 2^32
  on.** A degree, exponent, multiplicity or shift from 2^32 on was cut to a 32-bit `std::size_t`. On the 32-bit Windows
  wheel, `mpoly.gcd` of `x^(2^32) - 1` and `x - 1` modulo 7 gave 1; the GCD of `(x^(2^32) + 2)(x - 1)` and
  `(x^(2^32) + 2)(x + 1)`, over the integers, the rationals or modulo a prime, in one variable or more, was wrong;
  `mpoly.factor` of `x^(2^32 + 1) - 1` gave `x - 1` alone, and that of `x^(2^32)` the multiplicity 0; the dense form of a
  polynomial in one variable could be written past its end; and `real.digamma` of `2^(2^33)` gave the ball
  `5.95408894355580e9 +/- 2.4e-10`, which does not hold the value, `5.95408894363914e9`. A GCD modulo a word prime now
  goes term by term, by repeated squaring, where the dense form of its larger operand does not fit, as on 64-bit builds.
  Where a dense form, a multiplicity or a shift does not fit a `std::size_t` (a polynomial in one variable of degree
  2^32 or more taken densely, a multiplicity of 2^32, `bigfloat::to_rational` and `to_integer`, the fixed-point scales
  of the real functions for arguments past 2^(±2^32)), a 32-bit build now throws `std::length_error` (Python:
  `OverflowError`) rather than cut it. 64-bit builds answer as before.
- **Ctrl-C stops `mpoly.divide`, `mpoly.gcd` in one variable modulo a word prime, and the balls, texts, floats and
  comparisons of algebraic numbers.** They released the GIL but did not poll: `mpoly.divide` of `(1 + w + x + y + z)^40`
  by its 20th power ran 25 s after the keystroke, `mpoly.gcd` of `x^(2^62) - 1` and `x^20000 + 3x - 1` modulo 65537 77
  s, `RealAlgebraic.to_ball(4000000)` of a root of `x^7 - x - 3` 38 s, its `to_string(600000)` 25 s, the comparison of
  `sqrt(2)` with `sqrt(2) + 2^-1000000` 13 s. The GCD now polls at each step of its remainders and each row of the
  products of its repeated squaring, and stops at once. Past 16 terms or a total degree of 64 for a division, past
  degree 16 or 1024 bits (of a coefficient of its minimal polynomial or of the precision) for an algebraic number, and
  for a comparison whose intervals do not already part, the call runs on a thread of its own that polls a stop flag at
  each term or refinement, and stops there: within half a second for most calls, but each refinement of a ball doubles
  its bits, so that near the end of millions of digits one refinement takes seconds (`to_ball(4000000)` above, 29 s in
  all, still ran up to 12 s after the keystroke); other calls stay on the calling thread. A comparison of two numbers
  below those sizes first refines their intervals up to 64 times on the calling thread, which settles `==` between equal
  numbers and most orders in microseconds, as before. In C++, `divide_if_exact`, `content` and `primitive_part` in
  several variables take a `stop_flag`, which the GCDs and the factorisations pass on; so do `real_algebraic::to_ball`,
  `to_double` and `to_string`, the new `real_algebraic::compare(a, b, stop)` (−1, 0 or 1), and
  `complex_algebraic::to_ball`, `to_string` and `to_doubles`.
- **`rational::to_double` and `bigfloat::to_double` keep the values below 2^-970 under flush-to-zero and
  denormals-are-zero**: they multiplied by a subnormal power of two, which those modes read as 0, so that a
  normal result came out 0. `real::interval::enclosing` relies on them.
- **Over GF(2) and the smallest fields, `mpoly.factor` tries each product of equal factors once**: when no
  point serves, Kronecker's substitution factors `f(t, t^b_1, …)` in one variable and recombines its factors; a factor
  repeated `m` times (a power of `t` divides it as soon as `f` has no constant term) was taken as `m` distinct ones,
  each product of `k` of them tried `C(m, k)` times. They now form one group whose multiplicities are enumerated.
  `x·(xyz + x + 1)·(xz² + y²)·(xyz² + xy + z)` over GF(2), whose image holds `t` 13 times among 25 factors, took 5.2 s;
  it takes 0.05 s.
- The 2026.12.23 entry of the series lifting gave "before" times that were not those of 2026.12.22.
  Measured on the wheels of both releases, through `mpoly.factor`, best of three: `x² − y^1000`, 1.5 s to 0.5 s;
  `x² − y^2000`, 10 s to 1.95 s (not 8 s to 0.44 s, nor past 120 s to 1.75 s).

### Changed

- **`mpoly.factor` over Z tries primes of growing size before the proven bound**: after the prime of 64 bits failed,
  Wang's lifting went straight to a prime above the proven bound, thousands of bits for high degrees. It now starts
  past twice the largest coefficient and doubles the size at each failure, each lifting certified by the product of
  its factors as before. `x² − 2^200·y^4000`, whose factors need 101 bits, took 142 s with a prime of about 4200 bits;
  it takes 13 s with one of 202 bits. A lifting that has just failed is no longer repeated with `lc` on every factor
  when `lc` is constant and the image's content ±1, where the two are the same lifting.
- **The GCD of two polynomials in one variable modulo a word prime answers at once**: Euclid's algorithm modulo the
  prime is the GCD there, but the result was still checked by dividing both operands, and the polynomial of higher
  degree was written with a word per degree. The check is gone, and a polynomial of few terms is first reduced
  modulo the other term by term, by repeated squaring. `mpoly.gcd` of `x^3000000 - 1` and `x - 1` modulo 65537
  took 2.95 s, 0.14 s now; at `x^1000000000 - 1` it needed 8 GB, now nothing. On 80 random products in two to four
  variables, over Z and modulo 2, 7 and 101, the factors and the GCDs are those of before, in the same time.
- **`ComplexAlgebraic` writes thousands of digits in milliseconds**: `str`, `to_string` and `complex()`
  narrowed the number's ball by isolating every root again at each doubling of the bits, for each part, which cost
  the square of the digits (a root of `x³ + x + 3` to 6000 digits: 1.9 s, 0.04 s in 2026.12.22). A number not real
  now takes Newton's iteration from its ball, the bits doubled at each step, proven by the disk of radius
  `n |f(z) / f'(z)|` that holds a root and lies inside the ball; a real one, its real isolation. 6000 digits take
  0.01 to 0.02 s for each root of `x³ + x + 3`, `x⁴ − 2` and `x⁵ − x − 1`, the text unchanged.
- **The multimodular Gröbner basis over Q confirms a candidate at the next prime**: after a reconstruction
  that succeeded it waited, like after one that failed, for an eighth more primes before the repeat that confirms it,
  so that it used up to about a quarter more primes than needed. A basis of 42 primes took 49; it takes 43.
- **`mpoly.power` computes small powers on the calling thread**: every power of two terms or more past the
  square ran on a thread of its own, so that Ctrl-C could stop it, and the thread cost some 40 µs, most of `(x + y)³`.
  The thread now waits for a power whose last squaring may pass 4096 products, the result holding at most
  `C(t − 1 + e, t − 1)` terms, or for a coefficient past 256 bits. `(x + y)³` takes 8 µs, 51 µs in 2026.12.23;
  `(x + y)^63`, the largest power of two terms on the calling thread, 0.11 ms.
- The fuzz campaigns fail when their oracle is missing and `ALGEBRAICAL_REQUIRE_ORACLES` is set, as in CI and the
  weekly long run (`fuzz/oracles.py`); locally they still skip. A missing SymPy, python-flint or mpmath passed the
  campaign without its having compared anything.
- `fuzz/poly.py` checks Gröbner bases past SymPy's reach: systems of up to five generators in up to four variables,
  over Q and over primes from 2 to just below 2^62, in each order, whose basis by `groebner_basis` (F4, the
  multimodular method over Q, FGLM for lex) must equal that of Buchberger's algorithm alone. Only small systems, which
  do not reach these paths, were compared with SymPy.

## 2026.12.23 — 2026-12-29

### Fixed

- **`ComplexAlgebraic` writes and converts itself without resultants** (audit A-14): `str`, `repr` and `complex()`
  computed the real and imaginary parts as algebraic numbers, a resultant of degree n² each (9.5 s for `repr` at
  degree 8). They now round balls of the number, refined until each part settles; a rational part (`0` in `0 + 2i`, or
  the `1` of `√2 + i`) is recognised exactly, its candidate read from a ball (twice the leading coefficient times the
  part is an algebraic integer) and checked by a GCD of degree n. `is_real()` calls the C++ test of the ball. At
  degree 20 each takes under 0.1 s. In C++, `complex_algebraic::to_doubles()` gives the two `double`s.
- **Over a small field, `mpoly.factor` again tries every point, and the other variables** (A-37, a regression of
  2026.12.22): when the other variables take at most 64 values, the points were to be taken all at once, but the
  search stopped at the third that served, and the lifting in another variable, given no point to start from, tried
  none. `x^30 - 1 - y^31 + y` over GF(31), irreducible, went to the recombination of 30 factors (about 6·10^8
  subsets); each point is now taken until an image is irreducible, here `y^31 - y + 1` at `x = 0`: at once.
- **No `ComplexAlgebraic` operation isolates roots with the GIL held** (A-25): an operand was rebuilt from its
  minimal polynomial and index (all its roots isolated, 0.5 s at degree 40) before the computation released the GIL;
  it is now rebuilt inside it.
- **Ctrl-C stops the matrices, the polynomials modulo a prime, `mpoly.power`, the functions of `real` and the algebraic
  numbers** (A-01, continued): `det`, `rank`, `rref`, `kernel`, `inverse`, `solve`, `charpoly`, `hermite`,
  `hermite_with_transform` and `smith`; `poly.roots`, `poly.is_irreducible`, `poly.square_free` and `poly.factor` modulo
  a prime; `mpoly.power`; every elementary and special function of `real`, of a `BigFloat` or of a `Ball`, and `pi` and
  `log_two`, of either; the arithmetic, powers and roots of `RealAlgebraic` and `ComplexAlgebraic`, their `roots`,
  `ComplexAlgebraic.from_index`, `conjugate`, `real` and `imag`. Ctrl-C waited for each to end (a 200 × 200 determinant
  of 200-bit entries, seconds; a Hermite form with its transform of 60 × 60 entries of 100 bits, much longer; `exp` at a
  million bits, 75 s; `gamma` at 20 000 bits, 14 s; the sum or the product of two complex algebraic numbers of degree 8,
  19 s). They run on a worker thread that polls a stop flag at each row, prime, remainder, squaring, term, round of
  Ziv's loop or point of a resultant, and stop within a tenth of a second; the functions of `real` only past 1024 bits
  or on huge exponents, and the arithmetic, `sqrt` and `round` of `real` never, a thread costing more than they do. In
  C++, the matrix functions, the residue polynomials' roots, irreducibility test and square-free decomposition, the GCD
  over a field, `pow`/`product` of `mpolynomial`, the functions of `real` (after the rounding mode), `ball::pi`,
  `ball::log_two`, and `roots`, `reciprocal`, `pow`, `root`, `conj`, `from_index`, `to_real`, `real` and `imaginary` of
  the algebraic numbers take a `stop_flag`, defaulted to none; `sum` and `product`, new, are `+` and `*` with one.
- Texts corrected (A-26, A-34): the order of the factors in the example of `mpoly`, and the `Fraction` coefficients
  of its Gröbner basis; `mpoly.reduce` names its own errors (a composite modulus serves while the leading coefficients
  are units) and `mpoly.factor` its `OverflowError`; the GCD's last resort is the subresultant sequence; the factor's
  prime and bound, its choice of variable, the limit of Kronecker's substitution (`2^20`).

### Changed

- **Gröbner bases over Q in lex, 4.3 times faster on large coefficients**: Katsura-7 in lex (1150 primes, coefficients
  of 21 000 digits) took 361 s, now 83 s. The multimodular method reconstructed every coefficient at each prime (125
  s of the time); it now tries once the primes have grown by an eighth, and first on the coefficient that failed
  last. The proof of the change of order summed fractions, a GCD per term (150 s); it sums integers over one
  denominator (9 s).
- **`mpoly.factor` lifts in series, quadratic in the degree** (A-17): where the image at 0 is not square-free, the
  lifting runs in powers of `y − a`, in which sparse factors are dense; it multiplied every factor again at each
  degree. It now keeps the target's and the factors' coefficients in `y − a` and the products' coefficients one
  degree at a time, a convolution per step, and tries the factors at degrees 1, 2, 4, … `x² − y^1000`: 8 s to 0.44 s;
  `x² − y^2000`: past 120 s to 1.75 s.
- **`ball` sums and products round their midpoint once**, to nearest, with half a unit of its last place as error
  unless the rounding was exact (which the exponents tell), not twice, downward and upward: at 128 bits a sum costs
  456 ns instead of 785, a product 1.2 µs instead of 1.6 (`+`, `*` of `Ball` alike), and the rounding's share of the
  radius is half what it was. The midpoint can differ in its last bit from before (nearest, no longer downward).
- `mpoly.factor` writes each factor's text once to sort them, not at each comparison (A-27).

## 2026.12.22 — 2026-12-28

### Fixed

- **Ctrl-C stops the Gröbner bases and normal forms** (audit A-15): `groebner_basis`, `normal_form` and each engine
  (Buchberger's algorithm, F4, FGLM, the multimodular method and its proofs) take a trailing `stop_flag`, polled at
  each unit of work (a term of a reduction, a row of F4's matrices, a monomial of FGLM, a prime, a step of a proof).
  `mpoly.groebner` and `mpoly.reduce` stop at Ctrl-C with `KeyboardInterrupt`, and `mpoly.reduce` always releases the
  GIL (A-19: `x^3000000` by `x - y` held it 5.6 s).
- **Normal forms cost the square of their length** (A-18): each term left in the remainder was taken out alone, the
  rest copied. The terms passed now leave together (`mpolynomial::move_leading`): 40 000 terms that nothing reduces,
  20.3 s before, take 0.016 s.
- **Two fast cases of the lex Gröbner basis were lost in 2026.12.20** (A-33): fewer generators than variables went to
  Buchberger's algorithm at once, though they may generate the whole ring, which the graded basis shows at once; they
  now take the graded basis first. Modulo a prime, FGLM takes quotients up to dimension 2048 (was 1024): a system of
  dimension 2028 modulo 32003 takes 10.6 s and 125 MB, where Buchberger's algorithm passed 4 GB in 88 s. Over Q, one
  image modulo a prime tells first whether the ideal is zero-dimensional within the bound, so a positive dimension no
  longer costs a proven graded basis dropped.
- **Factorisation over a small field used Kronecker's substitution too soon, deaf to Ctrl-C** (A-29): when no point
  served in the main variable (frequent over GF(2)), it factored a univariate polynomial of degree `Π (deg + 1)`. The
  other variables, in which the polynomial stays separable, are tried first; the substitution now stops at degree
  `2^20` with `std::length_error`. When the field has no more points than the 64 drawn, each is taken once, in order,
  with no further rounds: `x² + x·y^N + x·y + 1` over GF(2) at N = 160, 2.2 s before, takes 0.065 s, and 0.72 s at
  N = 500. The univariate `factor` over GF(p) takes a `stop_flag` (each degree of the distinct-degree factorisation,
  each split), and `poly.factor` with a modulus stops at Ctrl-C.
- **`mpoly.factor` over Z sought a prime of thousands of bits** (A-16): the proven bound holds `2^(Σ degrees)`, and
  `x² − y^N` needed a prime of about `N` bits found by one uninterruptible `next_prime`. Wang's lifting runs first
  modulo a prime of 64 bits, certified by the product of its factors; the bound serves only after, and the search for
  its prime polls the stop flag at each candidate. `x² − y^1000`: 11.2 s before, 1.46 s.
- The README's state of the `poly` layer names the complex algebraic numbers and the factorisation in several
  variables (A-26).

## 2026.12.21 — 2026-12-27

### Fixed

- **The multivariate GCD modulo a composite gave wrong answers, silently**: 1 for 2 and 4 modulo 6, `x` for `2x` and
  `4x`, where the univariate GCD refuses. `gcd` and `groebner_basis` over `Z/nZ` now throw `std::domain_error`
  (Python: `ValueError`) unless `n` is prime or 1, as `factor` did: they need a field, and a zero divisor hidden in a
  content escapes any check made coefficient by coefficient.
- **A moved-from `fq_field` or `fq` wrote past its storage**: the implicit moves left them empty, and `fq{v, field}`
  or `fq::generator(field)` then wrote a coefficient that did not exist. Their moves now leave `GF(2)` and its zero,
  without allocating (`noexcept`), which every operation reads as such.
- **A moved-from `complex_algebraic` threw on `to_rational()`** (audit A-22), and so on `z + 1` and the like: it read
  its emptied polynomial as `0/0`. It reads it as `x` now, as its other operations did; each is tested on one.
- **`ComplexAlgebraic` equality** (A-23): against NaN or an infinity (a `float`, `Decimal`, `BigFloat` or a `complex`
  part) it raised `ValueError` or `OverflowError`; it is now `False`. A `BigFloat` compares exactly, as with
  `RealAlgebraic`, so `==` is transitive across the three.
- **`ComplexAlgebraic.from_index` accepted a reducible polynomial** (A-24): `x^2 - 1` gave a number that printed `-1`
  and was unequal to `-1`. The polynomial is factored first, and a reducible one raises `ValueError`.
- `mpolynomial::to_string` puts a coefficient that is a sum, of an extension field, in parentheses before its
  monomial (`(a + 1)*x1`, was `a + 1*x1`), as `polynomial` did.
- The fuzz campaigns: `fuzz/real.py` drew its points from `hash()` of a string, which `PYTHONHASHSEED` changes, so a
  seed did not replay its run (now a CRC); `fuzz/poly.py` checks for python-flint at the start and skips with a
  message without it (A-31), where it stopped on `ImportError` at the first factorisation over GF(p) it drew.
- `algebraical.matrix.__all__` lists `lll_floating` and `lll_floating_with_transform`; `release.yml` reads by default
  (`permissions: contents: read`), its publishing jobs asking for more; `CITATION.cff` describes the library as it is;
  `make bench-compare`, which had no script to run and always failed, is gone.

### Changed

- **SciForge v2026.12.0** (was v2026.10.7) in CI and the CMake fetch: its gates and release run nothing under
  `make -n`, `-q` or `-t`, stop on a signal, push the release atomically and refuse a HEAD behind the remote, and
  `coverage-gate` requires 0 missed on each dimension.

## 2026.12.20 — 2026-12-26

### Fixed

- **Lex bases no longer change order where it is needless** (audit A-32, a regression of 2026.12.19): every lex
  basis went through grevlex and FGLM, whose echelon form keeps about `2.5 D²` words, `D` the dimension of the
  quotient, so `x^10000 - 1` in lex took 2 GB where it was immediate, and `x^100000 - 1` would have taken 200 GB.
  Buchberger's algorithm now serves at once when the generators' leading monomials are pairwise coprime (a basis
  already: only the inter-reduction is left), when they are fewer than the variables (positive dimension, by Krull's
  theorem), and past a quotient of dimension 1024 (`fglm::dimension_bound`, 21 MB). `x^100000 - 1`, the pair
  `x^300 - 1`, `y^300 - 1` and a parametrisation `x - f(t, u)`, … are immediate again, over Q and modulo a prime.
- **Coprime sparse polynomials made the multivariate GCD quadratic in the degree** (A-12): the modular GCD computed
  `bound + 1` images before it looked at the first. It now stops at the first image of degree 0 in the main variable
  (the image's degree is never below the GCD's), in Zippel's interpolation and in the dense one over an extension:
  `gcd(x·y^N + 1, x + y^N)` at N = 100 000 takes milliseconds over Z, Q and modulo 65537 or 7, where N = 8 000 took
  7.2 s and N = 40 000 ignored Ctrl-C. Newton's interpolation polls the stop flag at each column and inverts each
  column's differences together (Montgomery's trick: one inverse where there were N).
- **Equal numbers hashed differently** (A-13): an irrational `ComplexAlgebraic` hashed its root's index with its
  minimal polynomial, and a number of Q(i) not as the equal `complex`, so a `set` kept `√2` twice (as `RealAlgebraic`
  and `ComplexAlgebraic`) and `ComplexAlgebraic(1 + 2j)` beside `1 + 2j`. It now hashes as `Fraction` for a
  rational, as `complex` of its rational parts in Q(i), and by its minimal polynomial alone otherwise, as
  `RealAlgebraic` does.

## 2026.12.19 — 2026-12-26

### Changed

- **Lex Gröbner bases by FGLM**: for a zero-dimensional ideal, `groebner_basis` in lex (and over Q in grlex for
  non-homogeneous generators) now finds the grevlex basis first (F4, multimodular over Q) and changes its order by
  Faugère, Gianni, Lazard and Mora's algorithm (`poly/fglm.hpp`), on words modulo the prime: the border's normal forms
  without any division, then the monomials of the new order tested for a linear dependence. Over Q, FGLM's bases
  modulo the primes are combined and reconstructed, and the result proven without S-polynomials: its leading monomials
  leave as many standard monomials as the grevlex basis's, and each element's exact normal form by that basis
  vanishes. Cyclic-5 in lex takes 5 ms modulo 32003 (3.8 s before) and 13 ms over Q (32 s), Katsura-4 over Q 26 ms
  (93 s), Katsura-5 0.23 s, Katsura-6 5.9 s, cyclic-6 0.21 s. Ideals of positive dimension keep Buchberger's
  algorithm.

## 2026.12.18 — 2026-12-26

### Changed

- **Gröbner bases modulo a word prime by F4**: in a graded order (`grlex`, `grevlex`) modulo a prime below `2^62`,
  `groebner_basis` (and Python's `mpoly.groebner`) runs Faugère's F4 (`poly/f4.hpp`): the pairs of least degree
  together, the reducers gathered by symbolic preprocessing, one sparse matrix reduced on words. Modulo 32003 in
  grevlex, Katsura-8 takes 0.23 s (23.6 s before), cyclic-6 6 ms (0.32 s), cyclic-7 0.32 s. Lex and other fields
  keep Buchberger's algorithm.
- **Gröbner bases over Q by the multimodular method**: in grevlex, or in grlex for homogeneous generators,
  `groebner_basis` combines F4's bases modulo the primes below `2^62` (while their leading monomials agree, the
  majority winning on a change), reconstructs the rationals (Wang), and proves the result before returning it: the
  generators and the S-polynomials reduce to zero by it (over the integers, without fractions), which with the leading
  monomials of one prime's basis settles it for homogeneous generators (by the Hilbert function); others are
  homogenized by a last variable first. Cyclic-6 takes 0.13 s (21.9 s before), Katsura-7 3.2 s (10.8 s), Katsura-8
  40.6 s (135 s), cyclic-7 26 s; the proof takes most of it. Lex and non-homogeneous grlex keep Buchberger's
  algorithm.

## 2026.12.17 — 2026-12-26

### Added

- **Finite fields chosen at run time**: `fq_field`, `GF(p^k)` for a prime `p` below 2^64 and a monic irreducible
  modulus of degree `k` (by default the least one, as for `gfq<P, K>`; a given one checked by Rabin's test), and `fq`,
  its element, which carries its field as `zmod` carries its modulus (`field/fq.hpp`). The ring operators, `/`,
  `inverse`, `pow`, `frobenius`, `trace` and `norm` into `GF(p)` (as `zmod`), text as a polynomial in `a`; elements of
  two fields throw `std::domain_error`. Polynomials over it work as over any field. C++ only for now.

### Changed

- **Multivariate GCD over small prime fields**: when Zippel's method runs short of points, Brown's dense
  interpolation over an extension `GF(p^k)` of more than 2^16 elements (the GCD of polynomials over `GF(p)`, monic,
  is the same over every extension), before the subresultant sequence. Over GF(7) at degree 9 in three variables,
  12 s by the subresultant sequence: 0.15 s; the slowest GF(p) cases of the fuzzer fall from 1.4–12 s to under 0.3 s.
- **Multivariate factorisation over GF(p)**: the main variable is the one of least degree (an image splits further
  with each degree), and when Wang's lifting fails, up to 16 rounds of points more are drawn, the lifting tried again
  at each image with fewer factors, then in each other variable in which the polynomial stays separable, before the
  power series: a product of three cubics over GF(7) in four variables, 27 s, takes 1 s; over GF(101) a factor
  `x³·a + b`, whose image has a root at every point (every residue is a cube there), 40 s by the series, 0.04 s.

### Fixed

- Products of sparse multivariate polynomials over a field with a context and a default element of another field
  (as `fq`) accumulated into the default element; they start from the ring's zero.

## 2026.12.16 — 2026-12-26

### Added

- **Multivariate factorisation**: `factor` of an `mpolynomial` over Z (the unit the content with the leading
  coefficient's sign, the factors primitive with positive leading coefficients) and Q (the unit the leading
  coefficient, the factors monic), by total degree then text (`poly/multivariate_factor.hpp`, `mpolynomial_factor`,
  `mpolynomial_factorization`). The content and the square-free parts in a main variable by GCDs, then for each part
  a point, the image factored over Z, and Wang's lifting modulo a prime with the factors' leading coefficients
  imposed (Wang's precomputation from the factors of the leading coefficient); when the image splits further than
  the polynomial, Zassenhaus's recombination of its factors lifted as power series. A stop flag is polled at each
  point, degree and subset. Random products of two to four factors in two to five variables: 7 to 26 times SymPy's
  speed. Over a prime field GF(p) too (the unit the leading coefficient, the factors monic): Yun's algorithm in
  characteristic p (p-th powers taken apart), the point and the image in GF(p), Wang's lifting with the leading
  coefficient on every factor, the recombination; Kronecker's substitution when the field is too small for any point.
  Python: `mpoly.factor(a, modulus=None)`. The fuzzer checks factorisations against SymPy's over Z and Q and
  python-flint's (`nmod_mpoly.factor`) over GF(p).

### Changed

- **Multivariate GCD over small prime fields**: Zippel's method now runs for every prime below 2^62, not only above
  1010; a field too small for its points finds out (the abscissas and the monomials' values must be distinct, the
  answer must divide). When its sparse interpolation fails (monomial values collide in a small field), a dense one
  follows, the images found recursively at every point, Brown's unlucky points (an image of higher degree) put aside
  and a lower one restarting the collection. The last resort, the remainder sequence, is now the subresultant one
  (Collins, Brown): exact divisions by known factors instead of a content at each step. A GCD in three variables of
  degree 6 over GF(101), 94 s by the primitive sequence, takes 30 ms; one in four variables of degree 10 over GF(101)
  0.28 s instead of 14 s; over GF(7) at degree 9, too few points for any interpolation, the subresultant sequence
  answers in 12 s where the primitive one took over a minute.

## 2026.12.15 — 2026-12-25

### Added

- **Gröbner bases**: `groebner_basis`, the reduced Gröbner basis of the ideal that polynomials over a field (Q,
  `Z/pZ`) generate, in the order they carry, by Buchberger's algorithm with Gebauer and Möller's criteria and the
  normal strategy; `normal_form`, the remainder of the multivariate division by a list. Cyclic-5 over Q in grevlex
  (20 elements) in 13 ms, SymPy 0.35 s; Katsura-5 69 ms, SymPy 0.84 s; cyclic-6 modulo 32003 0.29 s. The reduction
  steps are members of `mpolynomial`: `subtract_multiple` (`p − c·x^m·g` by one merge) and `take_leading`. Python:
  `mpoly.groebner` and `mpoly.reduce`. The fuzzer checks bases against SymPy's.
- **Powers and roots of real algebraic numbers**: `pow(x, k)` for an integer `k` (`y^k mod f`, a constant for a
  rational power, else the square-free part of `res_y(f(y), D·t − R(y))`, no factorisation), `root(x, n)` the real
  `n`-th root (a root of `f(y^n)`), and `pow(x, p/q)`. `(2^(1/5) + 3^(1/3))^7`, of degree 15, in 1 ms. Python:
  `RealAlgebraic.__pow__` (an `int` or a `Fraction`) and `RealAlgebraic.root`. The fuzzer checks both against SymPy.
- **Complex algebraic numbers**: `complex_algebraic` (`poly/complex_algebraic.hpp`), a root of an irreducible integer
  polynomial named by its index among the roots `complex_roots` gives at 64 bits, so that equality is exact and
  immediate; `roots`, `i()`, `from_index`, the four operations, `conj`, `pow`, `real()` and `imaginary()` as
  `real_algebraic`, `to_ball`, `to_string`, and the embedding of a `real_algebraic`. Python:
  `algebraic.ComplexAlgebraic` (mixing with `int`, `Fraction`, `complex` and `RealAlgebraic`). The fuzzer checks the
  operations against mpmath's roots at 130 digits, and the minimal polynomials' irreducibility with SymPy.

### Fixed

- **`complex_roots`** refused ordinary polynomials and broke its contract (since 2026.12.13). With 0 among the roots
  and non-real ones (`3x⁴ + 3x³ − x`), the point Aberth's iteration sent toward 0 never settled and the exponent left
  the range (`OverflowError`): the factor `x` now comes out first, 0 being a real root. A move dividing by an exact
  zero (`(x − 1)(x² + 10^80)`, from the regular starting circle) made a point NaN for good: it now takes a step of its
  own size and goes on. Balls rounded to the precision after the proof could meet, and nothing compared the roots of
  different square-free parts: the final balls are now compared across all parts and the real roots, and those that
  meet take twice the bits. Two conjugate pairs 10^−65 apart at 8 bits took 17 s, their points stuck on the real axis:
  a point whose disk meets the axis now starts the next precision half a radius off it (0.07 s). The order is
  documented as that of the midpoints (roots of equal real part in no particular order).
- **Multivariate GCDs and divisions** (unreleased before 2026.12.14, which shipped them). The heuristic GCD could
  return a proper divisor of the GCD: its least point `ξ` could equal twice a common root (`(x − 10000)(2x ± 1)` gave
  1); the bound is now `2⌊‖f‖/|lc f|⌋ + 4`, past twice a Cauchy bound. The GCD cost memory and time in proportion to
  the degree (`gcd(x^(10^9), x)` modulo 7 ran out of memory): the monomial contents come out first, and the remainder
  sequence and the contents visit only the powers present (`gcd(x^100000 − 1, x − 1)` modulo 7 in 0.4 s).
  `coefficients_in` computes its size in 64 bits and throws `std::length_error` past what a vector holds.
  `divide_if_exact` over Z and Q answers "does not divide" (`x + y^(2^63−1)` and `xy`) instead of throwing
  `std::overflow_error`, as soon as a quotient term is too high in a variable. `p *= p.leading_coefficient()`
  multiplied the later coefficients by the changed first one; the scalar is now copied. A variable modulo 1 was not
  zero. `mpoly.derivative({}, i)` raised; zero now has every number of variables. The exponent limit is documented as
  2^63 − 1 (it said 2^64 − 1), with the `std::overflow_error` of `from_terms`, `from_integers` and, over `Z/nZ`,
  `divide_if_exact`; `mpoly`'s docstrings mention `OverflowError`, and say that an integral `Fraction` counts as an
  integer, as the code has it.
- **Decimal text** given to `algebraical.real` (`real.exp("0.1", 200)`) was rounded to 53 bits whatever the
  precision asked (since 2026.12.9); it is now read at that precision, as a `Fraction` is.
- **`gamma` and `digamma` at `±2^−k`** in a directed rounding did not end for large `k` (since 2026.12.10 and .11):
  `±2^k − γ` lies within 1 of a power of two, which Ziv's loop parted only at about `k` bits. Past `k = p + 4` the
  result is now `±2^k` nudged, at once.
- **Eight elementary functions** (`sin`, `tan`, `atan`, `asin`, `sinh`, `tanh`, `asinh`, `atanh`) at a tiny argument
  of more bits than the result went through Ziv's loop, which did not end for a halfway case far down (since
  2026.12.9): the direct answer `x ± δ` now holds on the grid of `max(p, x's bits)`.
- **`tanh` of a ball** near `3·2^58` threw `std::range_error` (`cosh²` leaves the range though `cosh` does not); the
  bound 1 now takes over a binade earlier. `lgamma`, `digamma`, `asinh` and `acosh` document the `std::range_error`
  (`OverflowError` in Python) they throw at the top of the exponent range.
- **`real_algebraic`**: `to_ball` with a precision past the limit refined the interval to it before refusing (it did
  not end; since 2026.12.10); the precision is checked first. Its `noexcept` moves allocated the polynomial `x` for
  the moved-from number, so that a failed allocation ended the program: the moved-from number now keeps an empty
  polynomial, read as `x`. `minimal_polynomial()` returns a copy.
- **Fuzzing**: the shapes behind the fixes above are drawn: a `complexroots` operation checked by certificates (the
  multiplicities, SymPy's count of real roots, disjoint rectangles, the sum and product of the roots), with 0 among
  the roots, tight clusters, several square-free parts and roots of very different sizes; GCDs with a common factor
  `y_i − c`, `c` from 10^4 to 10^6, and exponents past 10^9; `gamma` and `digamma` at `±2^−k` far below `2^−(p+310)`;
  tiny arguments of more bits than the result, halfway cases among them.
- **Ctrl-C** now stops lattice reduction (`lll`, `lll_with_transform`, `lll_floating`,
  `lll_floating_with_transform`), the factorisation of integer and rational polynomials, `real_root_intervals`,
  `real_roots`, `complex_roots` and the multivariate `gcd`: each takes a `stop_flag` (null by default) polled between
  units of work, and the Python binding runs them past a size test on a thread of its own, as `ntheory.factor` does.
  The multivariate division and GCD now always release the GIL.
- **Multivariate GCD modulo a prime**: it ran the primitive remainder sequence, whose coefficients in the other
  variables swell; two polynomials in three variables of degree 13 modulo 65 537 took 132 s. For a prime between 1010
  and `2^62` it now runs Zippel's sparse method with that prime (1 ms there), checked by division, with the remainder
  sequence after four failed draws and for every other modulus.

## 2026.12.14 — 2026-12-24

### Added

- **Polynomials in several variables**: `mpolynomial<R>`, sparse over the integers, the rationals and the residues,
  its terms sorted in the monomial order it carries (`lex`, `grlex` or `grevlex`). Construction from terms (like
  monomials added), constants and variables, a univariate polynomial in one variable; the terms, the coefficient of a
  monomial, the leading term, the total degree and the degree in a variable; evaluation, substitution of one variable,
  derivatives, the coefficients in one variable, a change of order and text. Products in a dense array when the
  exponents' box is small, otherwise by Johnson's heap on monomials packed in one word (the exponent vectors past
  it). Fateman's `f·(f + 1)`, `f = (1 + x + y + z + t)^15`: 0.32 s, SymPy 4.9 s. Python: the module
  `algebraical.mpoly`, polynomials as `dict`s from exponent tuples to coefficients (`mul`, `power`, `derivative`,
  `evaluate`, `to_string`). A C++ `std::overflow_error` now reaches Python as `OverflowError`.
- **Exact division and GCDs in several variables**: `divide_if_exact` by Monagan and Pearce's heap division (the
  quotient's terms in order, stopping at the first term `b` does not divide), over Z, Q and a field `Z/pZ`; `gcd` over
  the integers by Zippel's sparse modular method (primes below `2^62`, the images scaled by the GCD of the leading
  coefficients, the parameters interpolated sparsely from a skeleton by transposed Vandermonde systems, the result
  checked by division), then the heuristic GCD of Char, Geddes and Gonnet, then the primitive remainder sequence;
  over Q through the integers, over `Z/pZ` by the remainder sequence; `content` and `primitive_part` over Z. A GCD
  of two products of 3 060 terms in four variables: 0.20 s, SymPy 2.4 s; of two sparse products of 12 terms in six
  variables, degree 55: 2 ms, SymPy 8.5 s. Python: `mpoly.divide` and `mpoly.gcd`. The fuzzer checks both against
  SymPy.

### Changed

- **Faster real roots**: the shift `g(x + 2^k)` of the continued fractions scales the coefficients, shifts by 1 with
  additions in place and scales back, instead of a shifted copy per addition; and the sign of `f` at a point is first
  sought in fixed point with a bound on the error, at twice the bits each time, the exact value only when that does
  not decide. Mignotte's `x^300 − 2(1000x − 1)^2` 0.57 → 0.15 s (sympy 0.21 s), the Chebyshev polynomial T200
  1.05 → 0.42 s (sympy 3.4 s), Legendre's P100 0.11 → 0.04 s, Wilkinson's degree 100 10 → 5 ms.

## 2026.12.13 — 2026-12-24

### Added

- **Complex roots**: `complex_roots(p, precision)` encloses every root of a polynomial over Z or Q in a
  `real::complex_ball` of `precision` bits, with its multiplicity, by increasing real part then imaginary part. Real
  roots come from `real_roots`, with an imaginary part of exactly 0; the others are found by Aberth's iteration and
  proven by Weierstrass's inclusion disks computed in complex balls, the working precision doubling until the disks
  are apart and narrow enough (Arb's `acb_poly_find_roots` scheme). Python: `poly.complex_roots(a, precision)`, a list
  of `(real, imaginary, multiplicity)`. Every root mpmath's `polyroots` finds at 400 bits lies in exactly one ball,
  10 to 15 times faster than it.
- **Complex balls**: `real::complex_ball`, a rectangle of two `real::ball`s, with negation, the conjugate, the four
  operations at a precision (a divisor that may be 0 giving the indeterminate ball), containment, overlap and text.

## 2026.12.12 — 2026-12-24

### Changed

- **Real roots by continued fractions**: `real_root_intervals`, `real_roots` and `real_algebraic` isolate the real roots
  by the method of Vincent, Akritas and Strzeboński (Möbius maps, Kioustelidis's bound, splits at 1) instead of
  Descartes's rule on bisected intervals, whose coefficients doubled in size at each level. Two close roots no longer
  cost seconds and gigabytes: Mignotte's `x^200 − 2(1000x − 1)^2` 92 s and 719 MB → 0.15 s and 55 MB (its degree
  300, beyond 2 GB before, 0.6 s), Wilkinson's degree 100 7.7 s → 10 ms, the Chebyshev polynomial T200 3.7 → 1 s
  (sympy 3.7 s). Each root still comes in a dyadic cell, found by signs on a grid that gallops toward the end the
  root lies close to; the polynomial is evaluated at a point by splitting its coefficients in halves, so its products
  are balanced. The intervals themselves differ from the earlier ones.
- **Faster Γ, `lgamma` and ψ at high precision**: the tangent numbers of Stirling's series are computed on limbs in
  place (a product by a limb, then a product added) instead of through integer temporaries, 3 times faster, and the
  balls of Γ and `lgamma` evaluate the function at the midpoint once instead of twice: Γ, `lgamma` and ψ about twice
  as fast at 1000 and 4096 bits (Γ at 1000 bits 8 → 4 ms, at 4096 bits 0.32 → 0.14 s, side by side on one machine).
- **ln 2 and π in one pass**: ln 2's three arctangent series are summed once for both bounds (twice as fast), and
  π's bracket takes each partial sum's value in the one direction it bounds, the last term's sign telling which
  (1.5–1.8 times as fast).
- **Stops within a curve**: ECM polls its stop flag between batches of stage 1's primes and of stage 2's giant steps,
  not only between curves (a curve at large bounds runs for seconds), and the quadratic sieve polls it at each column
  of its elimination.
- **Python releases the GIL more often**: for every real or ball operation past 1024 bits (was 4096) or on an argument
  past 2^4096 (`sin(BigFloat("1e100000"), 53)`), for Γ, `lgamma`, ψ, `erf` and `erfc` at any precision, for long
  texts and large ratios read or written, and for every comparison, ball, text and `float` of a `RealAlgebraic`. An
  interrupted computation's thread is joined without the GIL on every way out. The extension checks the tuples it is
  handed (kind, sign of the magnitude, missing operands) instead of reading them as something else.
- `zmod` `inverse` of zero throws `algebraical::division_by_zero` (a `std::domain_error`) when the modulus is above 1.

### Fixed

- The balls of `asin`, `acos`, `atanh` and `acosh` within 2^−32 of ±1 were indeterminate at any precision: the bound
  that decides the domain was rounded to the radius's 32 bits. It now has the midpoint's precision.
- `real_algebraic` was convertible from `bool` (then failed to compile); it takes the built-in integers only.

## 2026.12.11 — 2026-12-23

### Added

- **`lgamma` and `digamma`** (`real/special.hpp`): `ln |Γ(x)|`, which never leaves the range (`x ln x` is held
  whatever `x`), and `ψ(x) = Γ'(x) / Γ(x)`, correctly rounded in every mode, from the shift and the Stirling series of
  Γ (ψ's series `Σ B_2k / (2k z^(2k))` from the same tangent numbers) and the reflections `ln(π / |sin(πx)|) −
  ln Γ(1 − x)` and `ψ(1 − x) − π cot(πx)` far below 0. Their balls: `lgamma` by its convexity between the poles (its
  ends, and `2 f(μ) − max f(μ ± r)` below), ψ, increasing, from its ends; indeterminate when the ball meets a pole.
  Python: `real.lgamma`, `real.digamma`. Fuzzed against mpmath's `loggamma` and `digamma`.

### Changed

- The ball of Γ above 0 is bounded by Γ's convexity (`2 Γ(μ) − max Γ(μ ± r)` below its least) instead of the dyadic
  bounds of its turning point.
- `real_algebraic::from_interval` refuses a linear polynomial whose root lies outside the interval (it ignored the
  interval), and divides out the content of the polynomial it is given.
- `Ball`'s `repr` carries its precision, and reads back (the indeterminate ball's too).

### Fixed

From an audit, each with a regression test:

- `gamma` of `2^56 ≤ |x| < 2^58` returned a wrong value (a multiple of ln 2 wrapped around 64 bits) instead of
  throwing `std::range_error`: Γ leaves the range from `|x| ≥ 2^56` (`gamma_limit`).
- `tanh(±∞)` in a directed rounding returned ±(1 − 2^−p), not ±1.
- `erfc` of a tiny argument looped toward 2^30 bits, or threw `std::range_error` on `x²`: it is 1 nudged.
- A moved-from `bigfloat` was a finite value of magnitude 0 (its text looped, division by it threw), a moved-from
  `real_algebraic` had the zero polynomial (out-of-bounds reads): both are now zero, as a moved-from `rational` is.
- `bigfloat::from_parts` overflowed 64-bit arithmetic on exponents near the ends of `int64_t` before its range check.
- `atan` far out and `acos` near 0 formed 2^(2^50) (memory exhausted): the arctangent of a tiny value is bounded
  directly.
- `real_algebraic::from_interval` with a polynomial of nontrivial content (2x² − 4) gave a number whose comparison
  looped; `to_double` of a rational rounded twice (subnormals); `to_string(0)` looped (it now throws).
- `real_roots(p, 0)` succeeded when `p` had no real root; `gfq<P, K>::to_string` did not check the base of zero;
  `gfq` accepted a modulus coefficient not below P.
- Python: a `Decimal` was rounded to 53 bits before comparing with a `BigFloat` (equal values with unequal hashes,
  false containment in a `Ball`), `rounded` rounded a fraction to nearest before the mode asked, `int()` and `hash()`
  of a far exponent formed 2^|e|, a precision of 0 passed on some paths, a ball function ignored an unknown rounding,
  and `RealAlgebraic` raised on a `Decimal` NaN or infinity and was unequal to an equal `float` or `BigFloat`.

## 2026.12.10 — 2026-12-23

### Added

- **The special functions of `bigfloat`** (`real/special.hpp`): `gamma`, `erf` and `erfc`, correctly rounded in the
  six modes, by Ziv's loop on proven brackets. Γ by Stirling's series after a shift (its remainder bounded by the first
  term left out; Bernoulli numbers from the tangent numbers, in integers), the reflection below `−2 (N + 1)`, and
  `(n − 1)!` exactly while it could be a rounding boundary; `erf` by Kummer's series `M(1, 3/2, x²)`, settled as ±1
  past `x² ≥ p + 3`; `erfc` without the cancellation of `1 − erf` (the difference past it, or the asymptotic series).
  Their balls: `erf` and `erfc` by a bound of the derivative, Γ from its ends (and its minimum across the turning
  point), reflected below 0, indeterminate at a pole. Python: `real.gamma`, `real.erf`, `real.erfc`. Tested during
  compilation; fuzzed against mpmath.
- **Real algebraic numbers** (`poly/algebraic.hpp`): `real_algebraic`, a rational or an irrational root of an
  irreducible integer polynomial held by an isolating interval. `real_algebraic::roots` gives the distinct real roots
  of a polynomial over Z or Q; comparison is exact; the sum and the product of two irrationals come from resultants
  (interpolated, then factored), with a rational operand from a substitution; `reciprocal`, quotients, negation;
  `to_ball`, `to_double`, `to_string`; `from_interval` rebuilds one from its minimal polynomial and interval. Python:
  `algebraical.algebraic.RealAlgebraic`, with the operators, the comparisons and a hash consistent with `Fraction`'s.
  Fuzzed against SymPy's roots evaluated to 120 digits.
- **The real roots of a polynomial over Z or Q** (`poly/real_roots.hpp`): `real_root_intervals` isolates them in
  increasing, disjoint intervals with dyadic ends, each with its multiplicity, by Descartes's rule of signs on bisected
  intervals (Vincent, Collins and Akritas) on each part of the square-free decomposition; `real_roots` encloses each
  in a `real::ball` of a chosen precision by Abbott's quadratic interval refinement, two balls that meet taking more
  bits until they part. Python: `poly.real_roots(a)` gives the intervals as `Fraction` pairs,
  `poly.real_roots(a, precision)` the balls as `algebraical.real.Ball`. Tested on Wilkinson's and Mignotte's polynomials and during compilation; fuzzed against
  SymPy's counts and Sturm's sequences.

### Fixed

- **Python: `algebraical.real` past 4096 bits read its operands without holding the GIL** (the computation releases
  it), which could crash the interpreter; the operands are now read before.

## 2026.12.9 — 2026-12-23

### Added

- **The elementary functions of `bigfloat`** (`real/functions.hpp`): `pi`, `log_two`, `exp` and `log`, correctly
  rounded in the six modes by Ziv's strategy on proven brackets (Chudnovsky's series by binary splitting for π, a
  Machin-like formula for ln 2, Taylor's series after halvings for `exp`, `atanh` for `log`, all in fixed point rounded
  toward each bound). The special values as IEEE 754 has them, `std::range_error` past the exponent range. Tested
  against mpmath's values in every mode, during compilation at 53 bits, and fuzzed against mpmath at a higher
  precision.
- **The trigonometric functions of `bigfloat`**: `sin`, `cos`, `tan` and `atan`, correctly rounded in the six modes.
  The reduction modulo π/2 takes π to as many bits as the argument's exponent needs (past 2^(2^24),
  `std::range_error`); `sin` and `cos` come from `1 − cos` of a halved argument, doubled back without cancellation;
  `atan` from halvings in fixed point. Tested against mpmath's values, near multiples of π and π/2, during compilation,
  and fuzzed against mpmath.

- **The inverse trigonometric and the hyperbolic functions of `bigfloat`**: `asin`, `acos`, `sinh`, `cosh`, `tanh`,
  `asinh`, `acosh` and `atanh`, correctly rounded in the six modes, with the special values of IEEE 754. Each
  argument is formed free of cancellation (`1 − x² = (1 − x)(1 + x)`, `y − 1 = x + x² / (1 + √(1 + x²))`, …) and
  bounded each way; the logarithm takes a bracket of its argument in one pass. Tested against mpmath's values near
  ±1, tiny and huge, during compilation, and fuzzed against mpmath.

- **Midpoint-radius balls** (`real/ball.hpp`): `ball`, a `bigfloat` midpoint and a 32-bit radius rounded upward.
  `add`, `sub`, `mul`, `div` (and the operators), `sqrt`, `exp`, `log`, `sin`, `cos`, `tan`, `atan`, `asin`, `acos`,
  `sinh`, `cosh`, `tanh`, `asinh`, `acosh` and `atanh` return a ball holding the image of every point of their
  operands' balls: the midpoint's rounding error plus the radii propagated by a bound of the derivative. Exact
  operands stay exact where the result fits; a ball meeting a pole or leaving a domain gives the indeterminate ball.
  `contains`, `overlaps`, `lower`, `upper`, `ball::pi` and `ball::log_two`. Tested in every branch and during
  compilation; the fuzzer checks the enclosures against exact values and mpmath's bounds at the operands' corners,
  midpoints and interior points.
- **`algebraical.real`, the Python binding of the floats and balls**: `BigFloat` (from `int`, `float`, `Fraction`,
  `Decimal` or decimal text; a precision of its own; the operators; comparisons and hashing consistent with Python's
  numbers; `as_integer_ratio`, `to_string`, `float`, `int`) and `Ball` (`contains`, `overlaps`, `lower`, `upper`,
  `Ball.pi`, `Ball.log_two`, the operators), with `add`, `sub`, `mul`, `div`, `rounded`, `sqrt`, `pi`, `log_two` and
  the fifteen elementary functions, each taking a precision and one of the six roundings, or a ball. An exponent
  past the range raises `OverflowError`. Tested against Python's `math` and the `decimal` module's correctly rounded
  `exp`, `ln` and `sqrt`, and under `mypy --strict`.

### Fixed

- **`bigfloat` addition and subtraction could be wrong under a deep cancellation**: an operand whose last bit lay
  three places below the result's precision was reduced to a sticky bit even when its leading bit sat next to the
  other operand's, so that, for instance, `1 − x` for an `x` near 1 with more bits than the precision lost the bits
  that made up the whole result. Such an operand is now kept exactly. Found by the arccosine's tests; the fuzzer now
  draws nearly cancelling operands, longer and at a lower exponent.

### Changed

- `isqrt` and `isqrt_rem` (and so `bigfloat`'s `sqrt`) use Zimmermann's recursive square root from 2048 bits, one
  division of half the size and a square of a quarter per level, and below it Newton's iteration from the root of the
  argument's leading half: 7 times faster at 20 000 bits.
- `log` of a `bigfloat` takes about `√p / 4` square roots of its reduced argument before the `atanh` series: 3 times
  faster at 10 000 bits.

## 2026.12.8 — 2026-12-22

### Added

- **The multimodular GCD over Z** (`poly/modular.hpp`, Brown's method): from degree 8, `gcd` of integer polynomials
  (and so over Q, the square-free decomposition and the factorisation) takes the monic GCD modulo primes below 2^62 by
  Euclid's algorithm on words, scaled to the leading coefficients' GCD and joined by the CRT; unlucky primes are
  told by their degree, and the result, tried by exact division, is never probabilistic. Degree 200 in 2 ms against
  the subresultant sequence's 0.37 s; operands of degree 400: 3 ms against 4.7 s; the square-free decomposition of a
  degree-100 polynomial 20 times faster, its factorisation 3 times. Tested against the subresultant sequence (random
  factors of up to 180 bits, leading coefficients and resultants that the first primes divide), during compilation,
  and fuzzed against SymPy.
- **The multimodular resultant over Z** (`poly/modular.hpp`): from degree 8, `resultant` (and so `discriminant`) of
  integer polynomials is Euclid's recurrence modulo the primes below 2^62 that divide neither leading coefficient,
  joined by the CRT, as many primes as Hadamard's bound on Sylvester's matrix needs: exact, 8 times faster than the
  subresultant sequence at degrees 100 and 200, 2 to 5 times between 15 and 40. Tested against Euclid's over Q, during
  compilation, and fuzzed against SymPy.
- **The real layer, its first part** (`real/value.hpp`, `algebraical::real::bigfloat`): binary floating-point numbers
  with a precision chosen per value (1 to 2^31 − 1 bits), the special values of IEEE 754, and six rounding modes
  (IEEE's five and away from zero). `add`, `sub`, `mul`, `div`, `sqrt` and `round` are correctly rounded, as MPFR's;
  conversions from and to integers, rationals and doubles, and decimal text read and written correctly rounded however
  far the exponent (Ziv's loop). Exponents within ±2^61, past which `std::range_error`. Tested to 100 % against an
  exact reference on fractions, during compilation, and fuzzed against that reference and against mpmath.

### Changed

- The word-sized arithmetic of the multimodular methods (Shoup's products, Garner's step, the primes below 2^62) is
  `ntheory/multimodular.hpp`, shared by the matrices and the polynomials; its 64 first primes are a table checked by
  the tests, rather than found by a primality test at each call.
- Inverses modulo a word-sized prime are the extended Euclidean algorithm on words (`word_inverse`) rather than
  Fermat's `a^(p − 2)`: about 36 divisions against 90 products, the cost that bounded Euclid's algorithm modulo a prime
  (the multimodular resultant 4 times faster with it) and the eliminations of the determinant and of Hessenberg's
  form.

## 2026.12.7 — 2026-12-22

### Added

- **`gf<P>`** (`field/gf.hpp`): the prime field `GF(P)` for a prime `P` below 2^64 fixed at compile time, checked
  prime during compilation; one word per element and an empty ring context, so polynomials and matrices over it hold
  no modulus. The operators, `inverse`, `pow`, and `sqrt`, `order`, `is_primitive_root`, `log`; `polynomial<gf<P>>`
  factors, finds roots, decomposes square-free and tests irreducibility (`poly/prime_field.hpp`, through `zmod`).
  A 200 × 200 determinant over `GF(2^61 − 1)`: 23 ms against `zmod`'s 96 ms; products of polynomials up to twice as
  fast. Tested against `zmod` (every pair in GF(2), GF(3), GF(7); random values modulo 2^61 − 1 and 2^64 − 59) and
  over polynomials and matrices.
- **`gfq<P, K>`** (`field/extension.hpp`): the finite field `GF(P^K)`, `K` words per element in an array, its
  irreducible modulus a template argument checked during compilation (Rabin's test), by default the least one of
  degree `K` found during compilation (AES's polynomial for GF(256)). The operators, `inverse`, `pow`, `frobenius`,
  `trace`, `norm`, `generator`, `from_coefficients`; polynomials and matrices over it. Tested on the field axioms
  over every pair of GF(4), GF(9) and GF(49), Fermat, generators, and the trace and the norm against the
  conjugates, up to GF((2^61 − 1)^2).
- The concept `residue_ring` (`zmod`, `gf<P>`) and `ring_traits<zmod>::modulus`.
- **The multimodular characteristic polynomial** (`matrix/modular.hpp`): over Z from order 12,
  `characteristic_polynomial` reduces the matrix to Hessenberg's form modulo primes below 2^62 and joins the
  polynomials by the CRT, as many primes as a bound of Hadamard's needs (exact, no unlucky prime): 25 times faster
  than Berkowitz's at 80 × 80 with 8-bit entries, 27 times at 100 × 100. Over Q, the polynomial of the integer matrix
  `d · A` scaled back: 125 times faster at 20 × 20, 280 at 30 × 30. Tested against Berkowitz's (dense, sparse,
  entries of 160 bits, block diagonal), during compilation on a 12 × 12 companion matrix, and fuzzed against SymPy
  at orders 12 to 20.
- A polynomial's coefficient that is itself a sum (over `gfq`) is written in parentheses: `(a + 1)*x + 1`.
- **Stopping long computations** (`core/stop.hpp`, LogicAL's convention): `factor`, `totient`, `moebius`, `divisors`,
  `multiplicative_order`, `is_primitive_root`, `primitive_root` and `discrete_log` take an optional `stop_flag`, a
  `const std::atomic<bool>*` polled before each curve of ECM, each polynomial of the sieve and each step of Pollard's
  rho; set, they throw `algebraical::stopped`. In Python, Ctrl-C now stops them (past 100 bits, 40 for the
  logarithm, they run on a worker thread while the caller polls the signal handlers); before, past 290 bits, ECM ran
  with no way to stop it.
- `algebraical::division_by_zero` (`core/error.hpp`), a `std::domain_error`, for every division by zero; Python maps
  it to `ZeroDivisionError`, as `int` and `Fraction` do.
- A fuzzing campaign for the field layer (`fuzz/field.py`): `gf<P>` and `gfq<P, K>` against arithmetic in
  `GF(p)[x] / (f)` written there, the default modulus found there independently (trial division, roots).

- **The multimodular determinant** over Z (`matrix/modular.hpp`), which `determinant` takes from order 16: the
  determinant modulo primes below 2^62 by Gaussian elimination on words with Shoup's products, joined by Garner's
  CRT until the primes' product exceeds twice Hadamard's bound, so exact. 100 × 100 with 64-bit entries: 0.086 s
  against Bareiss's 1.4 s; 200 × 200: 1.2 s against 36 s. Fuzzed against SymPy at orders 16 to 24.

- **LLL with a floating-point pass**: `lll_floating` and `lll_floating_with_transform` (Python: `matrix.lll_floating`,
  `matrix.lll_floating_with_transform`), a basis with `lll`'s guarantees, checked exactly, but not the textbook's:
  Nguyen and Stehlé's L² on the exact Gram matrix, in 63-bit software floats (`matrix/floating.hpp`, the same result
  on every target and at compile time), then the exact reduction. A dense 30 × 30 matrix of 400-bit entries: 0.19 s
  against 0.39 s; as fast as the exact reduction on knapsack lattices. Fuzzed with an exact check of the conditions.
- Faster factorisation over Z: van Hoeij's lattices take the floating-point pass, and the exact reduction's Gram
  determinants give the Gram–Schmidt norms the recombination needs. SD6, the degree-64 Swinnerton-Dyer polynomial:
  0.46 s, against 2.1 s.
- **The modular Hermite form** (Domich, Kannan and Trotter; Cohen's algorithm 2.4.8 by rows), which `hermite_form`
  and so `smith_form` take for a matrix of full column rank from 8 columns: a nonzero minor `D` (rows independent
  modulo a prime, their multimodular determinant) bounds every entry. A random 35 × 30 matrix: 7 ms against the
  classical elimination's 38 s; 100 × 100 in 1.4 s. Fuzzed against the reference at 8 to 12 columns.

### Changed

- Python: a polynomial division by zero raises `ZeroDivisionError` (was `ValueError`).
- `binomial` multiplies its factors by halving and divides once by `s!`, rather than `s` products and divisions in
  turn; its largest `n`, `2^64 − 1`, no longer wraps. Documented: below `2^n`, it needs no size guard on a 64-bit
  target.
- The rational `pow` builds its result with the canonical constructor, as its documentation said, without a GCD.
- The error contract (README, design.md) lists every type thrown and what `std::invalid_argument` covers.

## 2026.12.6 — 2026-12-22

### Added

- **Lattices over Z** (`matrix/lattice.hpp`): `hermite_form` and `hermite_with_transform` (the row Hermite normal
  form, by Bézout's row combinations, with the unimodular `U` such that `U · A = H`), `smith_form` (the invariant
  factors), and `lll` / `lll_with_transform`, Lenstra, Lenstra and Lovász's reduction in exact integer arithmetic
  (Cohen's integral algorithm 2.6.7) for any `δ` in `(1/4, 1)`. `constexpr`, 100 % covered, fuzzed: the Hermite form
  against a reference by another algorithm, the Smith form against SymPy's invariant factors, LLL against SymPy's
  algorithm basis for basis, every transform by its product and its determinant ±1. The fuzzing found that SymPy
  1.14's LLL rounds `μ` through a float, wrong past 2^53; its oracle makes that rounding exact.
- **Python:** `algebraical.matrix.hermite`, `hermite_with_transform`, `smith`, `lll` and `lll_with_transform`.
- **Van Hoeij's factorisation over Z**: from ten modular factors on, the recombination reduces a lattice of power
  sums (traces of `lc(f) · α`) by the exact LLL instead of trying subsets, keeps only the vectors whose Gram–Schmidt
  norm proves them possible, and reads the factorisation from a partition whose blocks divide `f`; the result is
  proven, the precision only decides how soon (more traces, then more Hensel lifting). The degree-32
  Swinnerton-Dyer polynomial: 1.8 s by subsets, 0.1 s now; the degree-64 one: 2.1 s (SymPy did not finish in
  200 s). Fuzzed against SymPy with products of eight to fourteen small factors and Swinnerton-Dyer polynomials.
- `nonzero_rows` (a matrix's nonzero rows, a basis of the row lattice of a Hermite form).
- **The characteristic polynomial** (`matrix/charpoly.hpp`): `characteristic_polynomial`, by Berkowitz's algorithm,
  which divides nowhere, over Z, Q and every `Z/nZ`; fuzzed against SymPy (modulo composites, the image of the
  integers'). Python: `algebraical.matrix.charpoly`.

### Fixed

From a second external audit, each reproduced first and now tested:

- **Moved-from values were invalid**: a moved-from `zmod` kept a modulus 0 beside the word form of the old one
  (arithmetic modulo 0, a division by zero in `==`); a moved-from `matrix` kept its shape over no entries (an
  out-of-bounds read through `m(0, 0)`); a moved-from `polynomial<zmod>` had the context 0. Each type now moves to a
  valid empty value: zero modulo 1, the 0 × 0 matrix, the zero polynomial modulo 1.
- **Sizes that wrapped around**: `rows · columns` (a product of a `2^32 × 0` and a `0 × 2^32` matrix, the identity of
  a transform), `polynomial::monomial(c, SIZE_MAX)`, Kronecker's packing, the left shift and the limb buffer's growth
  now throw `std::length_error` instead of sizing a container too small (`core/size.hpp`: `checked_product`,
  `checked_sum`). `lll` rejects more rows than columns before it sizes its arrays.
- **Modulo a composite, a pivot is the first unit of its column** when there is one: `[[2, 1], [1, 1]]` modulo 6,
  invertible, threw from `determinant`, `rref`, `rank`, `kernel`, `inverse` and `solve`. The determinant no longer
  inverts its last pivot, which is a factor only: `det [[2]] (mod 6)` is 2, and over Q one inversion fewer.
- `m *= m(0, 0)` and `p *= p.coefficients()[0]` read the scalar after the first entry had changed.
- The equal-degree splitting computed `(p^d − 1)/2` for `p = 2` and for a factor already irreducible, which it does
  not use (a huge power modulo a large prime); `divide_if_exact(0, b)` reported no quotient; the discriminant's sign
  took `n(n − 1)` in 64 bits; van Hoeij's pruning keeps at least one vector.
- `div_rem`'s documentation: a divisor whose leading coefficient is not a unit is accepted when `deg a < deg b`, which
  divides by nothing (as the tests already required).
- From the audit's follow-up: `solve` takes its pivots in `A`'s columns only, so a singular `A` modulo a composite is
  reported as singular rather than as a zero divisor met in `B`; `monomial(0, k)` allocates nothing; Kronecker's
  unpacking checks its bit indices as the packing does; mypy no longer accepts any attribute of `algebraical` (the
  lazy `__getattr__` is hidden from it).

### Changed

- The `ring` concept requires what `polynomial` and `matrix` use: the compound operators and `to_string`.
- `ring_traits<zmod>::context` returns the modulus by reference, without a copy.
- The characteristic polynomial reads the entries directly, reuses one vector for `A₁ · v` and skips the last
  product, which nothing uses; the Smith form takes one Hermite form a pass (it took two, and one twice at the start).
- **Python:** an `int` entry or coefficient is passed as it is, not through a `Fraction`; `lll`'s `delta` takes every
  entry type; `import algebraical` gives mypy the submodules' types; `mypy --strict` is clean.
- `make typecheck` checks the Python annotations with `mypy --strict`; every header's `\file` names its path.
- README's status, `design.md`'s namespace of `matrix` and its layering of `matrix` and `poly`, and the
  factorisation header's description of van Hoeij's algorithm brought up to date.
- `integer`'s constructor from a built-in integer, `rational`'s default constructor and its `==` are `noexcept`.
- **CMake:** the install rules are an option, `ALGEBRAICAL_INSTALL`, on by default only for the top-level project; a
  project that adds AlgebraicAL as a subdirectory no longer gets its `USE_CCACHE` option or its compile database; the
  config package is installed under `share/cmake/algebraical` (it is the same on every architecture) and the
  include directory follows `CMAKE_INSTALL_INCLUDEDIR`; the competition runner is given GMP's and FLINT's include
  directories.
- **Packaging:** a stale in-place build of the extension can no longer ride into a wheel through `package-data`;
  MSVC builds the extension with `/permissive- /bigobj /W4`.

## 2026.12.5 — 2026-12-21

### Added

- **The matrix layer** (`matrix/`): `matrix<R>`, dense over Z, Q and the residues modulo `n`, with its context
  beside its entries; construction from rows, from integers and as identities, entries, the transpose, text and the
  ring operators. Over Z, `determinant` and `rank` by Bareiss's fraction-free elimination; over a field, `rref` (with
  the pivot columns), `rank`, `determinant`, `kernel`, `inverse` and `solve`; `trace` over every ring. `constexpr`,
  100 % covered, fuzzed against SymPy's `DomainMatrix` (and a reference modulo composites).
- **Python: `algebraical.matrix`**, matrices as lists of rows over the integers, the rationals or the residues
  (`modulus=`): `mul`, `det`, `rank`, `rref`, `kernel` (a list of vectors), `inverse` and `solve` (a vector or a
  matrix on the right), the large ones without the GIL.
- **Roots of polynomials** (`poly/roots.hpp`): `roots` over GF(p), from each part of the square-free decomposition,
  whose linear factors `gcd(f, x^p − x)` gathers and Cantor and Zassenhaus's splitting separates (the rest is never
  factored), and the rational roots of a polynomial over Z or Q, from its linear factors; each root with its
  multiplicity (`polynomial_root<R>`), increasing. The zero polynomial throws `std::domain_error`. `constexpr`, 100 %
  covered, fuzzed against SymPy.
- **Python: `algebraical.poly`**, polynomials as lists of coefficients from the constant up, over the integers, the
  rationals (`Fraction` coefficients) or the residues (`modulus=`): `mul`, `div_rem`, `gcd`, `gcdext`, `resultant`,
  `discriminant`, `square_free`, `factor`, `roots` and `is_irreducible`, the long ones without the GIL. Typed (mypy
  strict).

### Changed

- **Factorisation over GF(p) is 10 to 65 times faster**: products modulo the polynomial are reduced by Newton's
  division (the power-series inverse of its reversal) from degree 16, and the distinct-degree factorisation takes
  `x^(p^d)` from a table of the Frobenius map packed by Kronecker's substitution rather than by repeated squaring.
  Degree 200 modulo `2^61 − 1`: 31 s before, 0.3 s now (SymPy: 15 s); modulo 65537: 3.3 s before, 0.16 s now, with
  the next entry.
- **`zmod` modulo one limb is about five times faster**: the modulus is prepared once (shifted, with its reciprocal),
  a product is reduced by Möller and Granlund's division by products (41 ns to 8 ns for `*=`), sums and differences
  are word operations, and the check that two residues share their modulus compares those words rather than the
  integers. The polynomial loops use the compound operators, sparing a temporary per coefficient.

## 2026.12.4 — 2026-12-21

### Added

- **The field layer begins: `algebraical::zmod`** (`field/zmod.hpp`, `field/functions.hpp`), a residue modulo any
  positive `n`, an element of `Z/nZ` (of `GF(p)` modulo a prime) that carries its modulus: the ring operators, also
  with integers, division by a unit, `inverse`, `pow` (in Montgomery's form for an odd modulus, negative exponents
  too), construction from a rational, and an error for residues of two moduli. `sqrt` takes any modulus: Tonelli–Shanks
  modulo each prime, Hensel's lifting to its power (bit by bit modulo `2^k`), values that share primes with `n`, then
  the CRT. `order`, `is_primitive_root` and `log` reach the multiplicative group. `constexpr`, tested against brute
  force below 300 and fuzzed against SymPy on composite moduli.

- **The polynomial layer begins: `algebraical::polynomial<R>`** (`poly/polynomial.hpp`, `poly/functions.hpp`), a
  dense polynomial in one variable over the integers, the rationals or the residues modulo `n`, which keeps its
  ring's modulus: the ring operators, evaluation, text, and products by Kronecker's substitution (one product of two
  integers, through Toom–Cook and the FFT) past a few coefficients. `div_rem`, `/` and `%` over a field,
  `pseudo_div_rem` over any ring, `derivative`, `compose`, `content`, `primitive_part`, `monic`, `gcd` (the
  subresultant sequence over Z, through Z over Q, Euclid's modulo `n`), `gcdext`, `resultant` (subresultants over Z)
  and `discriminant` (the derivative at its formal degree, also in small characteristic). The concepts
  `algebraical::ring` and `algebraical::field` and `algebraical::ring_traits` (`field/ring.hpp`) say what a coefficient
  ring must offer. `constexpr`, 100 % covered on each ring, fuzzed against SymPy over Z, Q and GF(p) and against
  references written in the campaign for composite moduli.

- **Polynomial factorisation** (`poly/factor.hpp`): `square_free_decomposition` over Z, Q and GF(p) (Yun's algorithm,
  with `p`-th roots for the multiplicities the characteristic divides), `factor` over GF(p) (distinct-degree, then
  Cantor and Zassenhaus's equal-degree splitting, the trace for `p = 2`, a fixed seed so that the result is the same on
  every run), over Z (Zassenhaus's: the best of three primes, multifactor Hensel lifting past Mignotte's bound,
  recombination by subsets of increasing size) and over Q, and `is_irreducible` over GF(p). A factorisation is a unit
  and factors with multiplicities (`polynomial_factorization<R>`), primitive with a positive leading coefficient over
  Z, monic otherwise, by degree then by coefficients. `constexpr` (over Z beyond Clang's default limit of constant
  evaluation for all but its steps), 100 % covered, fuzzed against SymPy.

### Fixed

- **A value moved from is canonical**: an `integer` moved from is zero, no longer a negative zero (equal to nothing,
  below 0, every bit set), and a `rational` moved from is `0/1`, no longer `0/0`. Both moves are `noexcept`.
- **The quadratic sieve's checks for enough relations run when due**: the pairs of partial relations are counted once
  the relations reach the number needed and each time they grow by a twentieth; a batch of relations could step over
  the narrow band in which the count ran. Parameters too small for the value (too few sieved primes, every `A` used)
  now throw `std::invalid_argument` rather than read past the factor base or search forever, and a half width that is
  not a multiple of 16 is rounded up rather than scanned past its end.
- **`rational`'s text and `double` edges**: zero with a huge exponent (`"0e999999999999999999"`) no longer computes a
  power of ten, an exponent's leading zeros no longer count against its 18 digits, and `to_double` of a value far past
  the `double` range returns an infinity or a zero without shifting a term by the length.
- **`factorial`** throws `std::length_error` past half the limbs a vector holds, as `pow` does, rather than loop forever
  at the largest argument.
- **The Python binding**: an error raised by an argument's `__index__` other than a `TypeError` propagates instead of
  being masked as one, and no reference leaks when a conversion fails half-way (a tuple's items are owned from their
  creation).
- `splitmix64::below`'s contract states its real bias (one part in `⌊2^32 / bound⌋`), and `iroot` converts its shift
  explicitly (a narrowing on 32-bit targets).

## 2026.12.3 — 2026-12-21

### Added

- **The self-initialising quadratic sieve (SIQS)** (`ntheory/qs.hpp`), wired into `factor` beside ECM: Knuth and
  Schroeppel's multiplier `k`, a factor base of primes over which `kn` is a square, polynomials
  `(A x + B)² − kn = A · g(x)` with `B` walked in Gray-code order (one addition per prime per polynomial), a `log p`
  sieve over `[−M, M)`, single large-prime partial joining, singleton pruning and bit-packed Gaussian elimination over
  GF(2). Balanced composites take about 0.17 s at 41 digits and 9 s at 65 digits. Past one limb, `factor` runs an ECM
  pretest for about a third of the sieve's expected time (from 165 bits) to catch smaller factors, then SIQS up to 290
  bits, and ECM alone past it. `constexpr`, at 100 % coverage, and fuzzed across every threshold.
- **The multiplicative group modulo `n`** (`ntheory/multiplicative.hpp`, and in Python): `multiplicative_order`,
  `is_primitive_root`, `primitive_root` (the least, or nothing when the group is not cyclic) and `discrete_log`, the
  least `x` with `base^x ≡ a (mod n)` for any modulus and any base, coprime to `n` or not. The logarithm splits by the
  CRT over the prime powers of `n` and by Pohlig–Hellman over the primes of the base's order, each digit by baby steps
  and giant steps up to 2^32 and by Pollard's rho past it: a 40-bit prime order in about a second. Fuzzed against
  SymPy, and against brute force for the bases SymPy cannot take.

### Changed

- **`pow_mod` and Baillie–PSW run in Montgomery's form** for an odd modulus up to 28 limbs: products reduced by
  Montgomery's interleaved reduction rather than divided, and `pow_mod` by fixed windows of 1 to 5 bits (by the
  exponent's length) rather than bit by bit, for every modulus. `pow_mod` gains 2.9 times on one limb, 4.9 on four,
  2.1 on sixteen; `is_prime` 3.5 times at 128 bits, 2.4 at 256, 1.6 at 1024. The Montgomery arithmetic moves from
  `ntheory` to `integer/montgomery.hpp`, beside a division arithmetic of the same interface for the other moduli.

## 2026.12.2 — 2026-12-20

### Added

- **`factor` splits cofactors past one limb by Lenstra's elliptic-curve method** (`ecm.hpp`), where it ran Pollard's
  rho in multiple precision, whose cost grows as the square root of the factor: Montgomery curves in Suyama's form on
  `x` alone, stage 1 by Montgomery's ladder (a batch that reaches every factor at once walked again prime by prime),
  stage 2 by the standard continuation with every point normalised by batch inversion, the bounds of GMP-ECM's
  levels for 15 to 40 digits, curves from a fixed seed (reproducible). A factor of 15 digits takes 0.1 s on average,
  20 digits 1.5 s, 25 digits 10 s, where rho needed hours past 20. Residues live in Montgomery's form (`montgomery.hpp`, CIOS products).

### Changed

- **Products past 12000 limbs run on Schönhage–Strassen's FFT** (squares past 14000): a negacyclic convolution over
  `Z / (2^N' + 1)`, where every root of unity is a power of two, so the transforms only shift, add and subtract; the
  pointwise products recurse from 6000 limbs. Portable and `constexpr`, like every kernel. Products, and the
  division, the radix conversions and the GCD that rest on them, become quasi-linear: 1.15 times faster than
  Toom-3 at 16384 limbs, 1.5 times at 65536 (the pointwise products, on the portable kernels, bound the gain).
- **Faster kernels under every product.** With a 128-bit type (GCC and Clang), `mul_1` and `addmul_1` accumulate
  `a·b + r + carry` in one double word; the schoolbook square takes its first row by `mul_1` and doubles and adds
  the diagonal in one pass (the full product below five limbs); Toom's 4-way product joins from 400 limbs (squares
  from 480), its interpolation and Toom-3's dividing by Hensel's exact division rather than a long division.
  Products, squares and divisions gain 7 to 20 % from 32 limbs to 4096 (GCC).
- **`gcdext` runs on half-GCD past 200 limbs**: each round's matrix carries the coefficient of `a` (its inverse
  applied to the pair's coefficients), then Lehmer's algorithm finishes. Half-GCD's corrections are not all Euclid's
  steps, so the coefficient is brought back into `(−b/2g, b/2g]`, where Euclid's lies: the result is the same as
  before, as documented. 1.2 times faster at 400 limbs, 2 at 2000, 2.7 at 4096; `mod_inverse` and `pow_mod`'s
  negative exponents follow.

## 2026.12.1 — 2026-12-20

### Changed

- **`integer` keeps two limbs inside the object** (`natural::limb_buffer`, which replaces `std::vector` as the
  magnitude's storage): a value below 2^128, and a product of two one-limb values, allocate nothing. One-limb
  sums are three times faster, products and divisions twice, modular powers on 64 bits twice, rational sums and
  products about 1.5 times. `sizeof(integer)` grows from 32 to 48 bytes.
- **`gcd` is subquadratic past 700 limbs**: Möller's half-GCD (2008), each half reduced from the leading bits of the
  pair and applied to the low bits only, with an in-place Lehmer base case that tracks the whole matrix. Twice as
  fast as Lehmer's algorithm at 4096 limbs, three to four times at 16384. `gcdext` keeps Lehmer's.
- **`gcd` with an operand on one word** reduces the other once and finishes with the machine GCD, without Lehmer's
  setup: twice as fast on small values.

## 2026.12.0 — 2026-12-20

### Added

- **The core** (`algebraical`): the limb and its word arithmetic (addition with carry, subtraction with borrow, the
  double-width product, Möller–Granlund 2-by-1 and 3-by-2 division by a reciprocal), each with a portable form on
  32-bit halves beside the `unsigned __int128` one; `splitmix64`; `freeze`.
- **The natural-number kernels** (`algebraical::natural`) on spans of limbs: addition, subtraction, products and
  accumulation by a limb, shifts, comparison, schoolbook, Karatsuba and Toom-3 multiplication and squaring, division
  by a limb, and division by a span (Knuth's algorithm D with a 3-by-2 quotient estimate, by halves past 32 limbs).
- **`algebraical::integer`**: an exact signed integer of any size, with the operators of a built-in integer (`/` and
  `%` truncating, `>>` flooring, the bitwise operators in infinite two's complement), division under four roundings
  (`div_rem`), conversion from and to text in bases 2 to 36 (by halves for long numbers), built-in integers and
  `double` (correctly rounded), and `freeze_integer`. Its functions are `pow`, `pow_mod`, `gcd` (Lehmer's, each
  matrix applied in one pass of 128-bit accumulators), `gcdext`, `lcm`, `mod_inverse`, `isqrt`, `isqrt_rem`,
  `iroot`, `is_perfect_square`, `factorial` and `binomial`. Everything is `constexpr`, held at 100 % coverage and against CPython's `int`.
- **`algebraical::rational`**: an exact canonical fraction over `integer`, with Henrici's sum and product, the
  order by cross products, text (`a/b` in bases 2 to 36, decimal notation in base 10), `from_double` (exact) and
  `to_double` (correctly rounded, ties to even). Its functions are `abs`, `pow`, `floor`, `ceil`, `trunc`, `round`,
  `continued_fraction`, `from_continued_fraction`, `convergents`, `limit_denominator` and `simplest_between`. All
  `constexpr`, at 100 % coverage, and fuzzed against `fractions.Fraction` (`fuzz/rational.py`).
- **`algebraical::ntheory`**, its first part: `is_prime` (Miller–Rabin with a deterministic set of bases below 2^64,
  on one limb by a reciprocal; Baillie–PSW above), `next_prime`, `prev_prime`, `primes_up_to`, `jacobi`,
  `kronecker`, `factor` (trial division, perfect powers, Pollard–Brent on one limb or in multiple precision),
  `perfect_power`, `totient`, `moebius`, `divisors`, `sqrt_mod` (Tonelli–Shanks) and `crt`. All `constexpr`, at
  100 % coverage, and fuzzed against SymPy (`fuzz/ntheory.py`, its oracle in `./.venv`).
- **The Python binding**, `scilang-algebraical` (module `algebraical`): `algebraical.integer` (`iroot`,
  `isqrt_rem`, `is_perfect_square`, `gcdext`), `algebraical.rational` (continued fractions, convergents,
  `limit_denominator`, `simplest_between`, on `Fraction`) and `algebraical.ntheory` (the whole layer, on `int`), with
  type annotations, the GIL released for long computations, the headers inside the package (`get_include()`), an abi3
  wheel per platform and free-threaded wheels for 3.14t and 3.15t (`release.yml`, on a version tag, by PyPI's Trusted
  Publishing); `make python`, `make python-test`.
- **`make compete`**: the integer layer head to head against GMP, FLINT and Boost.Multiprecision.
