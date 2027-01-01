# AlgebraicAL — design

AlgebraicAL (*Algebraic Algorithmic Library*) is the SciForge ecosystem's library for **exact and algebraic
computation**: arbitrary-precision integers and rationals, number theory, modular arithmetic and finite fields,
correctly rounded multiprecision reals with rigorous error bounds, polynomials, and exact linear algebra. It is a
leaf, like NumericAL and LogicAL: a header-only C++20 library that depends on nothing but the C++ standard library.
Its abi3 Python binding (`scilang-algebraical` on PyPI, module `algebraical`) is built on SciForge's binding substrate.

NumericAL computes approximately, in floating point. LogicAL decides and searches. AlgebraicAL computes **exactly**,
or, for the reals, with an error bound it can prove. All three work on concrete structures: an integer, a polynomial
given by its coefficients, a matrix over a field. AlgebraicAL knows nothing of expressions, symbols or rewriting.
Those belong to SciLang, which reaches the library through narrow seams:

- `factor`, `integrate`, `limit` and `series` in SciLang turn an expression into the polynomial they need, call
  AlgebraicAL, and turn the answer back into an expression;
- the numeric tower of SciLang (Integer ⊆ Rational) holds AlgebraicAL's `integer` and `rational`;
- GeometricAL, when it exists, will take its exact predicates (orientation, in-sphere) from here.

## Ambition and competitors

AlgebraicAL measures itself against the established libraries, by speed and by answers:

| Domain | Competitors | Oracle in the fuzz campaigns |
| --- | --- | --- |
| integers | GMP (`mpz`), Boost.Multiprecision `cpp_int` (header-only), FLINT `fmpz` | CPython `int`, gmpy2 |
| number theory | PARI/GP, FLINT, GMP-ECM | SymPy, PARI (cypari2) |
| rationals | GMP (`mpq`), FLINT `fmpq` | `fractions.Fraction` |
| modular and finite fields | FLINT, NTL | python-flint, Galois |
| multiprecision reals and balls | MPFR, Arb (now in FLINT) | mpmath, python-flint `arb` |
| polynomials | FLINT, NTL, Singular, PARI | SymPy, python-flint |
| exact linear algebra | FLINT, LinBox, PARI | SymPy, python-flint |

What none of them offers, and AlgebraicAL does: the whole stack, header-only, with no dependency, under the MIT
license, and **usable during compilation**. A factorisation, a resultant or a Gröbner basis computed in a
`static_assert` is checked by the compiler and costs nothing at run time.

## Layers

```
        matrix          poly                 exact linear algebra; polynomials, their GCD, factorisation, roots
           │              │
           └──── field ───┤                  Z/nZ, GF(p), GF(p^k); the ring and field concepts
                  │       │
              rational   real                canonical fractions; correctly rounded floats, balls
                  │       │
                  └ ntheory                  primality, factorisation, modular roots, CRT, sieves
                     │
                  integer                    natural-number kernels on limb spans; the signed `integer`
                     │
                    core                     limbs and wide words, splitmix64, freeze
```

| Layer | Namespace | Inspired by | Oracle (fuzz) |
| --- | --- | --- | --- |
| `core` | `algebraical` | GMP's `longlong.h`, Möller–Granlund | exhaustive tests, `unsigned __int128` |
| `integer` | `algebraical`, `algebraical::natural` | GMP's `mpn` and `mpz` | CPython `int` |
| `ntheory` | `algebraical::ntheory` | PARI, FLINT | SymPy, CPython |
| `rational` | `algebraical` | GMP's `mpq` | `fractions.Fraction` |
| `real` | `algebraical::real` | MPFR, Arb | exact reference on fractions, mpmath |
| `field` | `algebraical` | FLINT, NTL | SymPy, brute force for small moduli |
| `poly` | `algebraical` | FLINT, NTL | SymPy, references for composite moduli |
| `matrix` | `algebraical` | FLINT, LinBox | SymPy |

A layer includes only layers below it, in the order of the headers rather than of the table: `matrix`'s dense
matrices, functions and lattices sit below `poly`'s factorisation (van Hoeij's recombination reduces lattices), and
`matrix`'s characteristic polynomial sits above `poly`'s polynomials; the header graph has no cycle. Each layer has one umbrella header, `include/algebraical/<layer>/<layer>.hpp`;
`<algebraical/algebraical.hpp>` includes them all.

### `integer`

Two levels, as in GMP:

- `algebraical::natural`: kernels on **spans of limbs** (little-endian `std::uint64_t` words), with no allocation of
  their own unless they say so. These are add and subtract with carry, multiplication by a limb, schoolbook
  multiplication and squaring, Karatsuba, Toom-3, Toom-4 and Schönhage–Strassen, Hensel's exact division by a
  limb, Knuth's division with a Möller–Granlund reciprocal and division by halves above it, shifts and comparison.
  The upper layers (polynomials over Z, modular arithmetic) use them directly.
- `algebraical::integer`: a signed value type over a normalised magnitude, with the operators of a built-in integer.
  `/` and `%` truncate, as in C++. `div_rem` also rounds by floor, by ceiling or by the Euclidean rule. `>>` floors,
  and the bitwise operators act on the infinite two's complement, as in Python. Beside them come powers, modular
  powers, GCD (Lehmer, then Möller's half-GCD on large operands) with Bézout coefficients, integer roots, factorial,
  binomial, and conversion to and from text in bases 2 to 36 and to `double`, correctly rounded.

The algorithms grow as the benchmarks demand, each behind a size threshold that a benchmark sets. Karatsuba, Toom-3
and Toom-4 multiplication, Schönhage–Strassen's FFT (its roots powers of two in `Z / (2^N + 1)`, so the transforms
only shift and add; the pointwise products recurse), division by halves (its cost a product's), radix conversion by
halves, half-GCD (the extended GCD's too, its coefficients brought back to Euclid's) and a magnitude that keeps two
limbs inside the object (`natural::limb_buffer`) are in; faster kernels (the pointwise products bound the FFT) and the
number-theoretic algorithms of the next layer come next, in the order the comparison with GMP (`make compete`,
recorded in BENCHMARKS.md) ranks them.

### `rational`

A `rational` is canonical: a numerator and a positive denominator with no common factor, zero being 0/1, so equality
is equality of the terms. Sums and products follow Henrici (the GCDs taken of the operands' terms before the
products, not of the result). It converts from built-in integers and `integer`, from text (`a/b` in bases 2 to 36,
decimal notation in base 10) and exactly from `double`, and back to `double` correctly rounded (ties to even, through
the subnormals and the overflow). Its functions are the four roundings to an integer, `pow`, continued fractions and
convergents, `limit_denominator` (Python's semantics, ties to the convergent) and `simplest_between` (Stern–Brocot).
The oracle is `fractions.Fraction`.

### `ntheory`

Below 2^64 the arithmetic stays on one limb: a product modulo `m` is a double-width product and one division by the
reciprocal of `m` (Möller–Granlund), so Miller–Rabin to the seven bases of Sinclair's set decides primality
exactly. Above, Baillie–PSW (strong base 2, then strong Lucas with Selfridge's parameters) has no known
counterexample; both run in Montgomery's form up to 28 limbs, where its quadratic product still beats Karatsuba's and a
division. Factorisation strips the primes below 1000, then perfect powers, then splits by Pollard–Brent on
one limb. Past one limb, Lenstra's elliptic-curve method (whose cost depends on the factor found) and the
self-initialising quadratic sieve (whose cost depends on `n` alone) share the work: up to 290 bits, ECM runs first for
about a third of the sieve's expected time (one level from 165 bits, two from 200, three from 240) to catch any small
factor, then the quadratic sieve finishes; past 290 bits, ECM runs alone. ECM uses Montgomery curves in Suyama's
parametrisation on `x` alone, stage 1 by Montgomery's ladder with a GCD every 64 primes (a batch that reaches every
factor at once is walked again prime by prime), stage 2 by the standard continuation with `D = 2310` and every point
normalised by batch inversion (one product a prime), residues in Montgomery's form
(`algebraical::detail::montgomery_ring`, the interleaved CIOS product). The quadratic sieve (`qs.hpp`) chooses Knuth
and Schroeppel's multiplier `k`, builds a factor base of primes over which `kn` is a square, generates polynomials
`(A x + B)² − kn = A · g(x)` with `A` a product of factor-base primes near `√(2kn) / M` and its `2^(s−1)` values of
`B` in Gray-code order so each switch updates the roots by one addition per prime, sieves `log p` over `[−M, M)`,
joins single large-prime partials, prunes singletons and eliminates over GF(2) with bit-packed rows, and takes
`gcd(X − Y, n)` on the dependencies.

The multiplicative group modulo `n` rests on the factors of `n` and of the `p − 1` of its primes, so on `factor`:
the group's order, from which an element's order comes by taking each prime out while the power stays 1. A discrete
logarithm to a base sharing primes with `n` tries the powers below `n`'s bit length one by one; past them, the base's
powers hold all of `n`'s part on its primes, which divides out, and the base is coprime to what remains. A coprime
base's logarithm splits by the CRT over the prime powers `p^k` of `n`, whose groups are cyclic but at 2, so that a
value of order dividing the base's is one of its powers (at 2, baby steps and giant steps decide it); each splits by
Pohlig–Hellman over the primes `q` of the base's order, each digit by baby steps and giant steps (a sorted table of
`√q` powers, so that it stays `constexpr`) up to `q = 2^32`, by Pollard's rho with Floyd's cycle finding past it.
Segmented sieves, Cipolla and the arithmetic functions beyond φ and μ come next.

### `field`

`zmod` is a value type, as `integer` and `rational` are, in namespace `algebraical` (not `algebraical::field`, which
would collide with the `field` concept). Each residue carries its modulus: an expression reads as with a
number, and mixing moduli is an error the type catches rather than a silent reduction modulo one of them. The
residue is held as its plain value, not in Montgomery's form: one product of two residues is one product and one
division either way, and the conversion into the form would cost as much again. Montgomery's form pays when many
products share one modulus, so it stays where they do: `pow` (through `pow_mod`), and the kernels of the layers above,
which will run on `montgomery_ring` and `division_ring` directly over arrays of residues rather than on `zmod`, whose
copies of the modulus would weigh on a polynomial's every coefficient.

A modulus of one limb is also kept in a word form, prepared once with it: shifted until its top bit is set, with that
divisor's reciprocal. A product of two residues is then one double-word product and one division by products (Möller
and Granlund's algorithm 4), sums and differences are word operations, and two residues share their modulus when their
word forms are equal (no comparison of integers). A product falls from about 41 ns to 8 ns, which makes the
polynomial algorithms over `GF(p)` about 1.6 times faster; a longer modulus takes the integer path.

A square root modulo any `n` factors it; modulo each `p^k`, `a = p^v · u` with `u` a unit has a root only for `v`
even, `p^(v/2)` times a root of `u` modulo `p^(k − v)`. That one comes from Tonelli–Shanks modulo `p`, lifted by
Newton's iteration (each step doubling the exponent, `2r` a unit) for an odd `p`; modulo `2^k` a unit has a root
only when it is 1 modulo 8 (from `k = 3`), and a root `r` modulo `2^i` gives one modulo `2^(i + 1)`, `r` or
`r + 2^(i − 1)`. The CRT joins the prime powers; the root returned is the smaller of it and its opposite, so modulo a
prime the same as `sqrt_mod`'s.

`gf<P>` is the prime field of a prime known at compile time, for the algorithms that run many operations over one
field (elimination, products of polynomials, the multimodular methods to come). Its element is one word, the
representative in `[0, P)`, and its ring's context is empty, so a polynomial or a matrix over it holds no modulus,
copies none and compares none; the modulus normalised with its reciprocal (`ntheory::detail::modulus64`) is a
constant of the type, and a product is one double-word product and one division by products. `P` is checked prime by
a `static_assert` (Miller–Rabin on Sinclair's bases, exact below 2^64). The branches of its arithmetic live in
functions that take `P` as an argument rather than in the class template, so that the coverage of one instantiation
does not ask for cases another `P` cannot reach. The functions on polynomials over it that `zmod` already has
(factorisation, roots, square-free decomposition, irreducibility) convert to `zmod`, run there and convert back,
in the same order; the elimination and the products run on `gf<P>` itself: a 200 × 200 determinant over
`GF(2^61 − 1)` takes 23 ms against 96 ms with `zmod`. Products of polynomials over `gf<P>` keep the schoolbook's to
112 coefficients, where Kronecker's substitution over integers starts to win (from 4 coefficients with `zmod`, whose
own products cost more).

`gfq<P, K, F>` is `GF(P)[a] / (f(a))` for a monic irreducible `f` of degree `K`, all three fixed in the type, so that
its context is empty too and its element is an array of `K` words with no allocation; the modulus being part of
the type, two fields of different moduli are different types. `F` defaults to the least monic irreducible
polynomial of degree `K` (its lower coefficients read as the digits of a number in base `P`, the constant first),
found during compilation once for each `P` and `K` (a variable template): candidates with a root among the first 64
elements of `GF(P)` are rejected by evaluation, the others by Rabin's test, `a^(P^K) = a` modulo `f` and
`gcd(a^(P^(K/q)) − a, f) = 1` for each prime `q` dividing `K`. `fq` over `fq_field` is the same field chosen at run
time, its element carrying the characteristic (ready for products) and the modulus as a `zmod` carries its modulus:
an algorithm over a small prime field that needs more points than the field has moves to an extension large enough,
the degree following the data. That copy of the modulus has a cost: each element made, copied or returned allocates
twice, its coefficients and its field's modulus. In the GCD over GF(7) that moves to an extension (three variables,
degree 9), the allocator, the frees and the copies take a quarter to 30 % of the time, the products in the extension
43 % (perf, GCC 15, `-O2`, Linux x86-64). Elements as flat words beside one modulus, in the GCD alone, would save at
most that share; the elements keep their field until a case needs more. The powers `a^(P^j)` come from `a^P`
raised to the `P` again for a small `P`, by composition for a large one (`(Σ c_i a^i)^P = Σ c_i (a^P)^i` over `GF(P)`:
`K` products rather than `log P`), and `a^P` itself by four-bit windows past 16 bits of exponent. Constant evaluation
counts every call, so the inner loops index raw pointers and, below 2^32, take the product of two words with one
remainder rather than the double-word division: GF(256)'s modulus costs Clang under 400 000 steps, GF((2^61 − 1)^3)'s
under 700 000; a larger `P` with a larger `K` should pass its modulus, which then costs one Rabin test. An explicit
`F` is checked irreducible by a `static_assert`; the default, all zeros, `x^K`, is reducible from `K = 2` and the
least for `K = 1`, so it cannot name a modulus by mistake. Products are schoolbook products reduced by `f`, the
inverse comes from the extended Euclidean algorithm over `GF(P)`, and the trace and the norm from the Frobenius map.
As with `gf<P>`, every branch lives in functions over spans of words that take `P` and `f` as arguments.

The concept `residue_ring` names `zmod` and `gf<P>` alike: an element's representative,
`value()`, and the modulus of a context, `ring_traits<R>::modulus`, by which polynomials and matrices write
themselves.

### `poly`

`polynomial<R>` is a value type in namespace `algebraical`, as `zmod` is, over any `R` that models the `ring`
concept (`field/ring.hpp`): a regular type with the ring operators and `ring_traits<R>`, which give the context its
elements share (nothing for the integers and the rationals, the modulus for residues), the image of an integer in the
ring of a context, and whether the ring divides. The polynomial keeps the context beside its coefficients, the
constant first and the last nonzero, so that its zero and its one exist before any coefficient does; over the
integers the context is empty. `Z/nZ` is taken as a field: an algorithm that divides throws, from `zmod`, when it
meets a leading coefficient that is not a unit, so a composite modulus serves until it meets a zero divisor.

Products go through Kronecker's substitution once the shorter factor has 4 coefficients (over the residues, where the
schoolbook reduces each product) or 4 plus the limb count of the largest coefficient (over the integers, where large
coefficients already make the schoolbook's products fast): both factors are evaluated at `2^w`, `w` wide enough that
no coefficient of the product reaches `2^(w − 1)`, the integers are multiplied by the integer layer (Toom–Cook, FFT),
and the product's balanced digits are its coefficients. Negative coefficients are packed apart and subtracted, so a
place never borrows from its neighbour while packing; the borrows come back in the digits.

Division with remainder needs a field (over the residues, a divisor led by a unit); pseudo-division works over any
ring. The GCD over the integers is Collins's and Brown's subresultant sequence on the primitive parts, each
pseudo-remainder divided by the factor it is known to hold, so the coefficients grow linearly, while the smaller
degree is below 8; from it, Brown's multimodular method (`poly/modular.hpp`): modulo each prime below 2^62 dividing
neither leading coefficient, Euclid's algorithm on words gives the monic GCD, scaled to `γ = gcd(lc a, lc b)` and
joined by the CRT. A prime that divides the cofactors' resultant gives a larger degree: one of smaller degree restarts
the CRT, one of larger degree is skipped. The balanced value is tried once it repeats, or at once when it is 16 bits
short of the moduli (a small GCD, one prime); tried means its primitive part divides both operands exactly, and then,
its degree being no smaller than the GCD's, it is the GCD: the answer is exact, only the number of primes is not
fixed beforehand. The 64 primes below 2^62 that the multimodular methods take first are a table (their distances to
2^62), so neither the GCD nor the determinant pays a primality test for them. The gain grows with the degree: 1.4
times at degree 8, 180 at 200 (2 ms), and Yun's square-free decomposition, made of GCDs, is 20 times faster at degree
100. Over the rationals,
the GCD is taken over the integers on the primitive parts and made monic; over the residues, Euclid's. The resultant
over the integers follows the subresultant sequence too (Cohen's algorithm 3.3.7), over a field Euclid's recurrence
`res(a, b) = (−1)^(deg a · deg b) · lc(b)^(deg a − deg r) · res(b, r)`; from degree 8 over the integers, that
recurrence modulo the primes below 2^62 that divide neither leading coefficient (there the resultant of the images
is the image of the resultant), joined by the CRT until the moduli exceed twice Hadamard's bound on Sylvester's
matrix, `‖a‖^(deg b) · ‖b‖^(deg a)`: 8 times faster at degree 100. Each step of Euclid's algorithm modulo a prime
divides by a leading coefficient, so its inverse is the extended Euclidean algorithm on words, about 36 divisions,
rather than Fermat's 90 products, which had cost more than the step's own `n` products below degree 100. The discriminant is taken with `p′` at its
formal degree `n − 1`, so that over `GF(q)` with `q` dividing `n` it is still the image of the integers' (SymPy takes
`p′` at its true degree there). SymPy 1.14's resultant has the wrong sign when the first polynomial has the smaller
degree and both degrees are odd; the fuzz campaign asks it the other way.

Factorisation starts from the square-free decomposition: Yun's algorithm over Z (on the primitive part, every
division exact by Gauss's lemma) and over Q (through Z); over `GF(p)` the same loop takes the factors whose
multiplicity `p` does not divide, and what remains is a polynomial in `x^p`, whose `p`-th root (the Frobenius is the
identity on `GF(p)`) is decomposed in turn, its multiplicities times `p`. Over `GF(p)`, each square-free part is split
by degree (`gcd(f, x^(p^d) − x)`, the powers by a table of the Frobenius map `h ↦ h^p` modulo `f`: the
`x^(i·p) mod f` packed by Kronecker's substitution, so that each power is `n` integer multiples summed and unpacked
once), then each product of factors of one degree by Cantor and Zassenhaus's random
splitting, `gcd(f, a^((p^d − 1)/2) − 1)` (the trace `a + a² + … + a^(2^(d − 1))` for `p = 2`); its generator has a
fixed seed and the factors are sorted, so the result is a function of the input. Products modulo `f` are reduced by Newton's
division from degree 16 (the inverse of `f` reversed, as a power series, makes a remainder two products), by the
schoolbook's below, where Newton's costs more, most of all in constant evaluation. Degree 200 modulo `2^61 − 1`
factors in about 0.3 s, 50 times SymPy's speed. Over Z (Zassenhaus's algorithm),
each square-free part is factored modulo the best of the first three primes that keep its degree and its
square-freeness (the fewest factors bound the recombination), the factorisation is lifted by Hensel's lemma
(quadratic steps, von zur Gathen and Gerhard's 15.10, along a balanced tree of the factors) to a modulus past twice
Mignotte's bound times the leading coefficient, and the subsets of the lifted factors, by increasing size, are tried:
a subset whose product times `lc(f)`, read in `(−m/2, m/2]`, has a primitive part dividing `f` is a true factor. The
worst case is exponential in the number of modular factors (Swinnerton-Dyer polynomials), so from ten modular
factors on van Hoeij's recombination replaces the subsets. The power sums of `lc(f) · α` over the roots of a true
factor are integers of modulus at most `n · R^j` (`R = |lc(f)| + max |f_i|`, Cauchy's bound); modulo `m` they are the
sums, over the factor's set of lifted factors, of each lifted factor's power sums (Newton's identities). The lattice
spanned by `[C · B | B · T mod m]` and `[0 | m · I]`, `B` a basis of the lattice in `Z^r` known to hold every true
factor's 0/1 indicator vector and `C = n · R^j`, holds each such vector with squared norm at most `C² · (r + traces)`;
after the `matrix` layer's LLL (its floating-point pass, then the exact one, whose Gram determinants give the
Gram–Schmidt norms exactly), the last vectors whose Gram–Schmidt norm passes that bound are dropped (no
short vector depends on them), and the first `r` coordinates of the rest, divided by `C`, give the next `B`. Up to four
traces join at a time, while `m` stays past `C` by a margin; when none can, the lifting goes on to `m²`. When the
reduced row echelon form of `B` is the indicator vectors of a partition and each block's factor divides `f`, the
blocks are the factorisation: no step rests on a heuristic, the precision only decides how soon. The degree-32
Swinnerton-Dyer polynomial (√2, √3, √5, √7, √11, 16 modular factors or more) is proven irreducible in 0.1 s, against
1.8 s by Zassenhaus's subsets alone and 0.16 s for SymPy; the degree-64 one (with √13) in 2.1 s, where SymPy did not
finish in 200 s. Over Z the whole algorithm exceeds Clang's default limit of constant evaluation (each residue copies
two integers); the compile-time tests run its steps one by one.

The roots over `GF(p)` need no factorisation: for each square-free part `f`, `gcd(f, x^p − x)` is the product of its
linear factors, which the equal-degree splitting separates. The rational roots over Z and Q come from the linear
factors of the factorisation over Z, `a·x + b` giving `−b/a`.

The real roots (`poly/real_roots.hpp`) are isolated by continued fractions, the method of Vincent, Akritas and
Strzeboński, on each part of the square-free decomposition apart, the positive roots of `f(x)` and of `f(−x)`. A node
is `g = (cx + d)^n f(M(x))` for a Möbius map `M(x) = (ax + b)/(cx + d)` with nonnegative entries, whose positive roots
are those of `f` in `M`'s interval; Descartes's rule counts them exactly when 0 or 1. Past 1, Kioustelidis's bound on
the reversed polynomial gives a power of two `2^k` below every positive root, and when it is at least 1 the node moves
past it (`g(x + 2^k)`, computed as `h(x/2^k + 1)` for `h(y) = g(2^k y)`: the coefficients scaled, shifted by 1 with
additions in place, then divided back exactly); otherwise it splits at 1 into `g(x + 1)` and `(x + 1)^n g(1/(x + 1))`, a root at the split
found exactly. The bisection it replaces (Vincent, Collins and Akritas) doubled the coefficients' size at each level,
so two close roots (Mignotte's `x^n − 2(1000x − 1)^2`, `2^-930` apart at degree 300) cost seconds and gigabytes; the
continued fractions grow them with the partial quotients only (0.15 s and 55 MB there; sympy's, on rational
intervals, 0.21 s; Wilkinson's degree 100 in 5 ms, the Chebyshev polynomial T200 in 0.42 s against sympy's 3.4 s).
Each root's
rational interval becomes a dyadic cell by the signs at grid points of half its width, galloping toward an end the
root lies close to (an end of the continued fractions may sit between two close roots) with the gallop's exponent
bisected once it overshoots; a rational root found at a split but not dyadic is isolated between lower bounds of the
two sides' roots, then put in a cell. Evaluating `f` at a point of `d` bits splits the coefficients in halves
(`low · 2^(d·|high|) + x^|low| · high`), so the products are balanced and Karatsuba's and Toom's apply where Horner's
rule would cost `O(n² d²)`; but a sign is first sought in fixed point, Horner's rule with `P` bits after the point and
a bound on its error, `P` doubling from 64 until the value lies past the bound (most points need far fewer bits than
the exact value's `n d`), the exact value deciding only past that. An explicit stack replaces the recursion. Roots of different parts are distinct, so
intervals that meet are bisected
until they part, each bisection keeping the factor's sign between the lower end and the root (taken from the
derivative where the end is itself a root). A ball of `p` bits comes from an interval refined until the end nearer
0 has `p + 2` bits more than its width, its midpoint rounded to `p` bits. The refinement is Abbott's quadratic interval
refinement: the secant through the ends guesses which of `N = 2^j` cells holds the root, the signs at that cell's ends
confirm it (then `N` is squared) or not (then `N` is square-rooted and the interval bisected), all in exact integer
evaluations at dyadic points; against bisection it is 8 times faster at 256 bits (the forty roots of the Chebyshev
polynomial T40 in 13 ms) and the more so at higher precision; two balls that meet both take twice the
bits until they part, as Arb's root isolation raises its working precision, so that each holds its root alone. The
fuzzer checks the intervals and balls against SymPy's count and multiplicities and Sturm's count on each, on
products of nearby linear factors and on Mignotte's polynomials, whose two roots lie a hair apart.

The complex roots (`poly/complex_roots.hpp`) follow Arb's `acb_poly_find_roots`: an approximation without proof, then
a proof. On each square-free part `f` of degree `n`, Aberth's iteration (each point moved by `N / (1 − N S)`,
`N = f/f'`, `S` the sum of `1/(z − z_j)` over the others) runs in `bigfloat` pairs at a working precision from `n`
points on a circle of the roots' geometric mean, at angles offset from the real axis. The proof is Weierstrass's
correction `W_i = f(z_i) / (a_n ∏ (z_i − z_j))`, computed in complex balls (`real/complex.hpp`, a rectangle of two
real balls): the disks of centre `z_i` and radius `n |W_i|` hold every root, and a union of `k` of them apart from the
others holds `k` (Braess and Hadeler). A disk that misses the real axis and every other disk holds one non-real root;
when such disks number `n` less the real roots, counted exactly by the isolation above, they are all of them, and the
real roots come from `real_roots`, so a cluster of real roots whose disks meet needs no separation in the plane.
Otherwise, or when a disk is wider than `2^(−p − 1)` of its centre's larger part, the working precision doubles and
the iteration resumes from its points. A non-real root's ball is the disk's square, the centre rounded to `p` bits.
Checked against mpmath's `polyroots` at 400 bits (every one of its roots in exactly one ball), 10 to 15 times
faster than it: 100 random roots at 64 bits in 1.1 s, against 14 s.

A polynomial in several variables (`poly/multivariate.hpp`, `mpolynomial`) is sparse, as FLINT's `fmpz_mpoly` and
Singular's are: its terms sorted in its monomial order, the greatest first, their exponents in one flat array of
`n` per term. The order is the polynomial's own (`lex`, `grlex` or `grevlex`), so that a Gröbner basis can choose it;
two polynomials of different orders, numbers of variables or rings do not mix. A sum merges two sorted lists. A
product takes one of three paths. When the box of the product's exponents (each variable from 0 to the sum of its
degrees in the factors) holds at most `2^22` cells and four per pair of terms, as for dense factors, each pair adds
its product into the cell of its monomial, numbered in mixed radix with `x_0` the most significant digit, which is
`lex` order (the graded orders sort the result); over the residues the cells hold the representatives' products as
integers, reduced once each. Otherwise Johnson's heap (as Monagan and Pearce use it) yields the product's terms in
order, one pending product per term of the shorter factor, each row entering when the row above pops its first. Its
monomials are packed one per word when they fit: fields that are linear in the exponents and compare, from the first,
as the order does (the exponents for `lex`; the total degree then the exponents for `grlex`; the total degree then the
partial sums `x_0 + … + x_k`, `k` from `n − 2` down, for `grevlex`, since between equal degrees the monomial whose
last differing exponent is smaller has the larger sum before it), so the heap compares words and a product's key is
the sum of its factors'. Past one word the heap compares the exponent vectors. Exponents and total degrees are kept
below `2^63`, checked before a product. Fateman's benchmark, `f·(f + 1)` for `f = (1 + x + y + z + t)^n`: `n = 15`
(3876 terms each, 46 376 in the product) in 0.32 s against SymPy's 4.9 s, `n = 20` in 2.5 s. The fuzzer compares
products with SymPy's, term by term in each order, over Z, Q and residues, dense and sparse.

Exact division (`divide_if_exact`) is Monagan and Pearce's heap division: the quotient's terms come in order, each the
current term (the dividend's next, less the pending products `b_i·q_j`, one per quotient term in the heap) divided by
the divisor's leading term; since the remainder of a division by one polynomial is unique, the division is exact only
if no term is left over, and it stops at the first.

The GCD over the integers (`poly/multivariate_gcd.hpp`) takes a monomial's directly, then tries Zippel's sparse
modular method. The contents in the main variable `x_v` (the first that occurs) come out, their GCD a factor of the
answer, and `γ`, the GCD of the leading coefficients in `x_v`, fixes the scale: the GCD `h` is known modulo a prime
only up to a unit of `Z_p(params)`, but `H = γ/lc(h)·h` is a polynomial whose every image is the monic univariate GCD
in `x_v` times `γ` at that point, so its coefficients can be interpolated one by one (Monagan's LINZIP avoids the cost
of `γ` when `lc(h)` is smaller; not yet here). Modulo each prime below `2^62`, the last parameter is put at a point
and the image found recursively gives the skeleton, the monomials of `H` in the other variables; at as many more
points as the degree bound in that parameter (`min(deg f, deg g) + deg γ`), the skeleton's coefficients come from
univariate GCDs at the powers `β, β², …` of one point for the other parameters, each term's value multiplied at each
step by its monomial's value at `β`, one transposed Vandermonde system per degree in `x_v` solved in `O(t²)` and
checked by one more equation; then Newton's interpolation in the parameter. A leading coefficient vanishing at a point,
two skeleton monomials alike at `β`, a degree or a term the skeleton does not expect, or a failed check gives the
prime up. Across primes, Garner's CRT combines images of equal degree and monomials (a smaller degree starts afresh, a
larger one is skipped), and once the balanced value repeats or is well below the moduli, its primitive part in `x_v`
is kept if it divides both. The points come from SplitMix64, the same on every run; the tests take primes from 1097
down, where unlucky primes are easy to build, and drive each failure modulo 5, where `y⁴ − 1` vanishes at every
point and `y⁵` equals `y`. Past the primes
(never at `2^62`) the heuristic GCD of Char, Geddes and Gonnet answers (the last variable at a large integer `ξ`, the
values' GCD read back from balanced digits in base `ξ`), then the primitive polynomial remainder sequence. Over Q the
GCD is the integer multiples' made monic. Over `Z/pZ`, for a prime below `2^62`, Zippel's method runs with that one
prime: contents out, `γ` the leading coefficients' GCD, the image's primitive part kept if it divides both, four
draws of points before the remainder sequence, which alone serves the other moduli (two polynomials in three
variables of degree 13 modulo 65 537 that it took 132 s over: 1 ms). It once started at 1010, for the points'
supply; but a small field that runs short of points finds out (the Newton abscissas and the monomials' values must
be distinct, the answer must divide both), so it serves every word prime, and the multivariate factorisation over
GF(101) met a GCD in three variables of degree 6 that the remainder sequence took 94 s over: 30 ms. A small field's
monomial values collide, which stops the sparse interpolation but not a dense one: after the sparse draws, as many
dense ones, each point's image found recursively and read in the skeleton's terms, Brown's unlucky points (an image
of higher degree in `x_v`, frequent when `p` is near the resultant's degree) put aside and an image of lower degree
restarting the collection from it (four variables of degree 10 over GF(101): 0.28 s against 14 s). The remainder
sequence that ends it all is the subresultant one of Collins and Brown, each pseudo-remainder divided exactly by
`β_i` known from the leading coefficients (`ψ_(i+1) = (−a_i)^(d_(i−1)) / ψ_i^(d_(i−1)−1)`, `β_(i+1) = −a_i
ψ_(i+1)^(d_i)`), only the last one's content computed; the primitive sequence's content at each step, GCDs
recursively, had made GF(7) at degree 9 (too few points for any interpolation) last over a minute: 12 s. Two products `f·u`, `f·w` of 3 060
terms in four variables, `f` of degree 8: 0.20 s against SymPy's 2.4 s (the heuristic GCD alone, 0.62 s); two sparse
products of 12 terms in six variables of degree up to 55: 2 ms against SymPy's 8.5 s (the heuristic alone, 4.8 s,
its integers growing with each variable evaluated).

A Gröbner basis (`poly/groebner.hpp`) comes from Buchberger's algorithm over a field. Pairs of elements wait with the
lcm of their leading monomials; the normal strategy takes the least lcm in the order, its S-polynomial is reduced by
the active elements, and a nonzero remainder, made monic, joins the basis through Gebauer and Möller's update (as
Becker and Weispfenning state it): of the new pairs, those whose lcm another's divides go, then those with coprime
leading monomials (Buchberger's first criterion); of the old, those whose lcm the new leading monomial divides
strictly on both sides; the elements whose leading monomial the new one divides stop reducing. At the end the active
elements are a minimal basis, and each reduced by the others gives the reduced basis, unique for the ideal and the
order. A reduction step `p − c·x^m·g` is one merge, since multiplying by a monomial keeps the order
(`subtract_multiple`). Over Q the coefficients are rationals, which grow; modular methods (Arnold's, or F4's linear
algebra modulo primes) are the next step. Cyclic-5 over Q in grevlex: 13 ms against SymPy's 0.35 s (the same 20
elements, 232 terms); Katsura-5: 69 ms against 0.84 s.

Modulo a prime below `2^62` in a graded order, Faugère's F4 (`poly/f4.hpp`) replaces it. It takes every pair of the
least lcm degree at once; the symbolic preprocessing gathers, for each monomial their two multiples `(lcm/lm g)·g`
reach, one multiple of an active element led by it (of the fewest terms), as long as new monomials appear; the
columns are the monomials met, in decreasing order, kept once in a hash table of exponents. The rows of the
preprocessing are pivots (their leading monomials distinct); of the pairs' rows the first at each leading column is
one too, and the others are reduced by the pivots and then by one another, densely on words with Shoup's products;
those left lead at monomials no active leading monomial divides and join the basis through the same Gebauer and
Möller update. The reduced basis comes from one last matrix, back-substituted from its least leading monomial up.
Modulo 32003 in grevlex: Katsura-8 0.23 s (Buchberger's 23.6 s), cyclic-6 6 ms (0.32 s), cyclic-7 0.32 s. In lex
the selection by degree runs against the order and the matrices swell (cyclic-5: over a minute, 3.6 s by
Buchberger's): lex goes through F4 in grevlex, then FGLM's change of order (below).

Over Q, in grevlex (or in grlex for homogeneous generators), the multimodular method runs on F4's bases: modulo the
primes below `2^62`, the generators times their denominators' lcm (a prime that kills a leading coefficient is
skipped), each basis combined by Garner's steps with those of the same leading monomials (a term missing on one side
counts as zero; on a change the majority wins, unlucky primes being finitely many), the rationals reconstructed by
Wang's method (each value first times the denominators' lcm so far, often already small), and the result returned
once a reconstruction repeats and is proven. The proof, for homogeneous generators: the generators reduce to zero by
the candidate `G` (`I ⊆ ⟨G⟩`) and so do the S-polynomials that Gebauer and Möller's criteria keep (`G` a Gröbner
basis); then in each degree `d`, `dim ⟨G⟩_d ≥ dim I_d ≥ dim (I_p)_d` (a rank over Q bounds one modulo `p`), and
`dim (I_p)_d`, the count of degree-`d` monomials the leading monomials of `G_p` divide, is `dim ⟨G⟩_d`, those of
`G` being the same: so `⟨G⟩ = I`, whichever primes were unlucky. Non-homogeneous generators are homogenized by a last
variable `h`, the least in grevlex (a homogenization's leading monomial is the polynomial's), and the basis found is
dehomogenized (a Gröbner basis of the generators) and reduced; grlex has no such order, and keeps Buchberger's. The
reductions of the proof run over the integers: each step scales the polynomial so that the leading term cancels
within them, and the content goes every eight steps (sparing the GCDs of rational arithmetic: 2.5 times faster).
Cyclic-6 takes 0.13 s (Buchberger's 21.9 s), Katsura-7 3.2 s (10.8 s), Katsura-8 40.6 s (135 s), cyclic-7 26 s; the
proof is 95 % of Katsura-8's time, the next thing to speed up.

In lex, and over Q in grlex for non-homogeneous generators, a zero-dimensional ideal's basis comes from its grevlex
basis by Faugère, Gianni, Lazard and Mora's change of order (`poly/fglm.hpp`), the quotient ring being a vector
space of finite dimension `D` over the standard monomials (those no leading monomial divides). Modulo a word prime,
on words: the border (a variable times a standard monomial, not itself standard) is taken in increasing order, the
normal form of a leading monomial being its element's tail negated, and of any other `m` that of `x_v` times a
smaller border monomial `m/x_v` (one exists: `m = x_i · b`, and a variable `v ≠ i` of `m`'s cofactor over a leading
monomial divides `b`), the products by `x_v` coming from forms already known. Then the monomials of the new order,
from 1, each kept one times each variable, those a new leading monomial divides skipped, the least first: each normal
form (a kept one's times a variable) is reduced by the rows of an echelon form, each carrying its combination of the
kept monomials; one that vanishes is an element `x + Σ c_j · kept_j`, the others are kept. Over Q, FGLM runs modulo
the primes on the proven grevlex basis (a prime that kills a denominator is skipped), its bases combined and
reconstructed as above, and the proof needs no S-polynomial: if the new leading monomials leave `D` standard
monomials and each element lies in the ideal (its normal form by the grevlex basis vanishes), they generate an ideal
within the leading ideal, whose `D` standard monomials are among theirs, so all. The normal forms are exact, over Q,
by the same border, each monomial's once (a vector sum, without the growth of reducing an element whose coefficients
run to thousands of bits by the basis: Katsura-5 0.23 s against 30.8 s). Cyclic-5 in lex takes 5 ms modulo 32003
(Buchberger's 3.8 s), 13 ms over Q (32 s); Katsura-4 26 ms (93 s), Katsura-5 0.23 s, Katsura-6 5.9 s (its last
element's coefficients near 6700 bits), Katsura-7 6 min (36 000 bits). A positive-dimensional ideal keeps
Buchberger's algorithm.

The factorisation of a multivariate polynomial over Z (`poly/multivariate_factor.hpp`; over Q through Z) first
takes out the content, the variables that divide, then in a main variable `x` the content (factored recursively)
and the square-free parts (Yun's algorithm, by multivariate GCDs). The main variable is that whose leading
coefficient has the least total degree, since the lifting imposes it on every factor: that choice alone made random
products in three to five variables up to three times faster. A square-free part in `x` alone is factored as a univariate polynomial.
Otherwise a point of the other variables is chosen (the origin first, then values in a range that widens) where
the leading coefficient does not vanish and the image `f(x, a)` stays square-free; of three such points the one whose
image has the fewest factors over Z is kept, at once when it is irreducible, which proves `f` irreducible. Of points
with as many factors, one that passes Wang's test is preferred: the values of the factors of `lc` (factored
first) each have a prime that divides neither the values before it nor the image's content times `lc`'s; while
none does, up to nine points are drawn, past the third from ranges 32 times wider, since monomial factors of `lc`
take the coordinates themselves as values and small coordinates rarely pass. The image's factors are lifted by
Wang's method modulo one prime `P`, the smallest above twice Mahler's bound `2^(Σ deg) |lc·f|_1` on the factors of
`lc·f` that divides neither `lc` nor `disc` of the image (so that the images stay coprime). Requiring `P` above
`|lc · disc|` instead made it 500 to 800 bits where the bound needs 30 to 100; dropping that alone halved the time.
The factors' leading coefficients are imposed. At a point that passes Wang's test, his precomputation gives each
image factor `h_i` the factors of `lc` whose values divide `lc(h_i)` times the image's content, as often as they do;
the constant left is shared out by GCDs, and the content left multiplies every factor and `f` (to the power `r − 1`).
Otherwise `F = lc^(r−1) f` and `lc` goes to every factor. Either way each factor's leading coefficient is replaced by
its own evaluated at the variables not lifted yet, one variable at a time, each Taylor coefficient of the error a
multivariate Diophantine equation solved recursively (Geddes, Czapor and Labahn's MultivariateDiophant), down to
`σ_i = (l_i / Π l_j) (ŝ_i c mod ĝ_i)` in `x` alone, the `l_i` the image factors' leading coefficients; a variable's
lifting stops once the error vanishes, so that a true factorisation costs the factors' support, not the bound's. The Taylor coefficients come from the binomial sums `Σ_j C(j, k) a^(j−k) e_j` (the shift they replaced
took three quarters of the time), the cofactors of each level once per variable. The factors lifted are read in
`(−P/2, P/2]` and made primitive in `x`; when they multiply back to `f` they are the factorisation. When they do not
(the image split further than `f`, or the prime was too small), the image's factors are lifted again, monic, as
power series in the shifted variables truncated past the degree any factor of `lc·f` reaches, and Zassenhaus's
recombination tries their subsets by increasing size, each product times `lc` shifted back, made primitive and kept
when it divides. With the precomputation and the smaller prime, random products of three or four factors in three
to five variables went from 1.0 to 5.2 times SymPy's speed to 7 to 26 times, ten to fifteen times faster than
before on the heaviest; two variables of degree 24 run 18 to 22 times as fast as SymPy.

Over a prime field `GF(p)` the factorisation follows the same lines with no prime to choose and no Wang
precomputation (whose test needs the integers' primes): the point is drawn in `GF(p)`, the image factored there,
and Wang's lifting runs with `lc` on every factor; a lifting that ends with no error is the factorisation (`Π u_i =
lc^(r−1) f`, so the primitive parts multiply to `f` by Gauss's lemma, each irreducible as its image), else the series
and the recombination. Characteristic `p` changes the square-free part: Yun's algorithm runs in a variable whose
derivative does not vanish (there is one unless `f` is a `p`-th power, `h(x)^p = h(x^p)` since the coefficients are
their own `p`-th powers, and then `h` is factored with the multiplicities times `p`); what it leaves, the factors
whose multiplicity `p` divides and those of vanishing derivative in that variable, is factored again, each factor
coming out once. Points are scarce in a small field, and an image is more likely to split there than over Z (a random
image is irreducible with probability about `1/deg`): the main variable is the one of least degree, and when the
lifting fails, up to 16 rounds of three points more are drawn, the lifting tried again at each image with fewer
factors (three cubics over GF(7) in four variables: 27 s by the series, 1 s); then the same in each other variable in
which `f` stays separable and primitive, `gcd(f, ∂f/∂x_w) = 1`, since some factors split at every point (`x³ − a`
over GF(p) when `3 ∤ p − 1`, every residue a cube: 40 s by the series over GF(101), 0.04 s). Past them the
recombination is the common case: a candidate is kept when it divides `l·rest`, `l` the leading coefficient of what is left, its primitive part computed
only then (a GCD per candidate had made one case over GF(5) last over a minute: 0.08 s). When no point serves within
64 draws, Kronecker's substitution `x_w ↦ t^(b_w)`, `b_w = Π_(u<w) (deg_u f + 1)`, maps `f` one to one onto a
univariate polynomial whose factors' subset products are read back digit by digit; its degree is the product of the
degrees, so it is only the last resort, and it refuses (`std::length_error`) past a word. python-flint's
`nmod_mpoly.factor` is the fuzzer's oracle there, SymPy having no multivariate factorisation over finite fields.

A real algebraic number (`poly/algebraic.hpp`, `real_algebraic`) is a rational, or an irrational root of an
irreducible, primitive integer polynomial held by an open interval with dyadic ends that holds no other root of it;
an irrational root never sits at a dyadic end, so the polynomial's sign there is never 0. The roots of a polynomial
come from its factorisation, a linear factor's root rational and the others' isolated. Two numbers compare by refining
their intervals until they part; two roots of one polynomial are one when their intervals meet, for intervals of the
dyadic grid are nested or disjoint, and each holds one root of the polynomial alone. The sum and the product of two irrationals are roots of `res_y(f(y), g(x − y))` and
`res_y(f(y), y^n g(x / y))`, each interpolated from its `m·n + 1` values at `x = 0, 1, …` (resultants of integer
polynomials), then factored; the result is the one root of a factor that the sum or product of the operands'
intervals meets, the intervals refined until one candidate is left. A rational operand needs no resultant: `x + r`
is a root of `f(x − r)`, `r·x` of `f(x / r)` and `1 / x` of `x^n f(1 / x)`, irreducible with `f`. A power `α^k`
takes `r(y) = y^k mod f` by repeated squaring, the coordinates of `α^k` on `1, α, …, α^(n−1)`: a constant is the
rational power; otherwise, with `r = R / D`, `res_y(f(y), D·t − R(y))` at `t = 0, …, n` interpolates the
characteristic polynomial of `α^k` over `Q(α)`, a power of its minimal polynomial, which is then its square-free part
(no factorisation); the root is the one the powers of the interval's ends meet (an interval of the dyadic grid never
holds 0 inside, so its powers are those of its ends). The real `n`-th root is a root of `f(y^n)`, factored: the
candidates whose intervals' `n`-th powers miss the operand's interval go (for an even `n`, the negative ones too),
until one is left; a rational exponent `p / q` is the `q`-th root to the power `p`. `(2^(1/5) + 3^(1/3))^7`, of degree
15: 1 ms. The fuzzer checks sums, differences, products, quotients, powers, roots and comparisons against SymPy's
roots evaluated to 120 digits: the minimal
polynomial irreducible, primitive, with one root in the result's ball, which holds the value. One function, not a
template, selects the root for every operation (an enumeration names it), so that its branches are covered once.

A complex algebraic number (`poly/complex_algebraic.hpp`, `complex_algebraic`) is a root of an irreducible, primitive
integer polynomial named by its index among the roots `complex_roots` gives at 64 bits: a computation in exact
arithmetic, so the index means the same everywhere, and equality is exact without any refinement (the same minimal
polynomial and the same index). The number keeps a ball that holds it and no other root; refining it takes the roots
at twice the bits and keeps the one ball that meets the current one, doubling again while more than one does (the
balls of one computation are disjoint and each holds a root, so the root's ball meets the old one and the others stop
meeting it once small enough: no case analysis, and no branch the tests cannot reach). The sum and the product reuse
the real numbers' resultants, a power their square-free characteristic polynomial, the reciprocal `x^n f(1 / x)`, the
conjugate `f` itself; the result is the candidate whose ball meets the ball arithmetic's on the operands' balls,
refined until one is left. The real and imaginary parts, `(z + z̄) / 2` and `(z − z̄)·(−i / 2)`, are real-valued
numbers turned into `real_algebraic` by the same meeting of balls. The fuzzer gives the driver the operands by
polynomial and index; the driver answers with their balls too, so that the checker finds them among SymPy's roots and
checks the result's minimal polynomial (one root in its ball) and value.

### `matrix`

`matrix<R>` is dense, its entries row by row in one vector beside the ring's context, as for `polynomial<R>`: even an
empty matrix knows its modulus, and the shape checks are functions that are not templates, compiled once for all
rings. Over Z, the determinant and the rank come from Bareiss's fraction-free elimination: each step replaces
`m[i][j]` by `(m[i][j] · p − m[i][c] · m[r][j]) / q`, `p` the pivot and `q` the previous one, and the division is exact
because every entry is then a minor of the matrix; the entries grow as the minors do (Hadamard's bound), never as the
fractions of Gaussian elimination would. A column without a pivot is skipped, which keeps the entries minors, so the
rank of a rectangular matrix comes from the same loop. From order 16 the determinant is multimodular instead
(`matrix/modular.hpp`): Bareiss's `n³/3` steps each multiply integers as large as the determinant, while modulo a
prime below 2^62 each step is one product of words, Shoup's (the row's factor prepared once, `⌊w · 2^64 / p⌋`, the
quotient estimated short by at most one). The primes are taken downward from 2^62 until their product exceeds
`2^(B + 1)`, `B` the bits of Hadamard's bound (the least over the rows' and the columns' norms), the residues joined
by Garner's step and the result taken in `(−M/2, M/2]`: exact whatever the residues, with no early termination,
which would be probabilistic. At 200 × 200 with 64-bit entries it takes 1.2 s against Bareiss's 36 s; below order 16
Bareiss's few products cost less than the primes' setting up. Over a field (Q, `GF(p)`), Gauss and Jordan's elimination
gives the reduced row echelon form with its pivot columns, from which the rank, the kernel (one vector per free
column, 1 there, minus the form's entries at the pivots), the inverse and the solutions of `A · X = B` (the form of
`[A | B]`) follow; the determinant is the product of the pivots of a forward elimination, whose last pivot is a factor only
and is not inverted. The pivot is the first nonzero entry of its column, and modulo a composite the first unit among
those when there is one: exact arithmetic needs no partial pivoting for stability, and over residues modulo a
composite the elimination works until a column holds no unit, where `zmod` throws. A system `A · X = B` takes its
pivots in `A`'s columns only, so a singular `A` is reported as such whatever `B` holds. The fuzzing compares every
operation with SymPy's `DomainMatrix` over Z, Q and `GF(p)`, and with a reference written in the campaign (the same
pivot rule) modulo composites.

The lattice reductions over Z are sequences of unimodular row operations. The Hermite normal form folds the rows
below each pivot into it by the transform `(s, t; −y/g, x/g)` of Bézout's coefficients, of determinant 1, then
reduces the rows above modulo the positive pivot; the same operations on the identity give `U` with `U · A = H`. The
form is unique, so equal forms mean equal lattices, which the tests and the fuzzing use to check LLL. The entries of
the rows below a pivot are not reduced on the way, and they explode: 38 s for a random 35 × 30 matrix of 8-bit
entries whose form has 1-bit entries. So a matrix of full column rank `n` from 8 columns takes Domich, Kannan and
Trotter's modular method (Cohen's algorithm 2.4.8, by rows): `n` rows independent modulo the first prime below 2^62
(Gaussian elimination on words that records its pivot rows; independent modulo a prime means independent over Q)
give a nonzero minor `D`, the multimodular determinant, a multiple of the lattice's determinant, so the lattice holds
`D · Zⁿ` and every operation can be taken modulo `R = D`. Each pivot row, once the rows below are folded into it,
is multiplied by the Bézout coefficient of its pivot against `R`, which makes the pivot `g = gcd(pivot, R)` (`R`
itself when the pivot vanishes modulo `R`), and `R ← R / g` for the next columns; the rows above are reduced at the
end. The entries stay below `D`: that 35 × 30 matrix takes 7 ms, 100 × 100 1.4 s. A rank-deficient or wide
matrix, or one whose rank drops modulo that prime, takes the classical elimination, so the form is always exact.
The Smith form alternates the Hermite forms of the matrix and of its transpose until it is
diagonal, then replaces each pair of diagonal entries by their gcd and lcm. LLL is Cohen's integral version
(algorithm 2.6.7): the Gram determinants `d_i` and `λ_{k,j} = d_{j+1} · μ_{k,j}` stay integers, every division is
exact, and the size reductions round `μ` to `⌊μ + 1/2⌋` exactly; it makes the exchanges and reductions of the
textbook algorithm on fractions, so the basis is the one SymPy's `DomainMatrix.lll` gives, except where SymPy's own
rounding (`math.floor` on its rationals, through a float) is wrong, past 2^53, which the fuzzing found: its oracle is
SymPy's code with that rounding made exact. The characteristic polynomial is Berkowitz's: with `A = (a, R; C, A₁)`,
`det(x·I − A)` is a lower triangular Toeplitz matrix (first column `1, −a, −R·C, −R·A₁·C, …`) times the coefficients
of `det(x·I − A₁)`, from the last diagonal entry up, `O(n⁴)` ring operations and no division, so one code serves Z,
Q and every `Z/nZ`, and the polynomial of an image is the image of the polynomial (which the fuzzing uses modulo
composites). Over Z from order 12 it is multimodular instead: modulo each prime below 2^62, elementary similarities
bring the matrix to Hessenberg's form, and the recurrence `p_m = (x − h_{m,m}) p_{m−1} − Σ_{i<m} h_{i,m} · (h_{i+1,i}
⋯ h_{m,m−1}) · p_{i−1}` over its leading principal submatrices gives the polynomial, `O(n³)` word products in all; no
prime is unlucky (the polynomial of the image is the image of the polynomial), and the primes' count is decided
beforehand, each coefficient being a sum of at most `2^n` principal minors, so below `2^n` times Hadamard's bound.
Berkowitz's cost on integers grows as `n⁵` for entries of fixed size, the multimodular one as `n⁴`: 1.4 times faster
at order 10, 25 times at 80. Over Q the polynomial is that of `d · A`, `d` the lcm of the denominators, its `k`-th
coefficient divided by `d^(n−k)`: Berkowitz on fractions pays a gcd at each step, and the integers' route is 125
times faster at 20 × 20.

LLL with a floating-point pass (`lll_floating`) runs Nguyen and Stehlé's L², simplified, before the exact reduction:
the Gram matrix exact (kept on the rows reached so far), the Gram–Schmidt coefficients recomputed from it in software
floats, a 63-bit magnitude and a 64-bit exponent on integer arithmetic alone (so the same basis at compile time and on
every target, where hardware doubles differ on 32-bit x87), each row size-reduced lazily (every `round(μ)` applied,
the coefficients recomputed, until all `|μ| ≤ 0.51`) and exchanged under Lovász's test for `(15δ + 1) / 16`. The rows
are changed exactly, so they stay a basis whatever the rounding, and a budget of exchanges and of rounds stops a pass
the precision fails; the exact reduction then completes it, on Gram determinants the shorter rows keep small, which
makes the guarantees exact. Measured: a dense 30 × 30 matrix of 400-bit entries 0.19 s against 0.39 s, a 60 × 60
q-ary lattice 1.7 s against 3.5 s, and van Hoeij's lattices on SD6, the degree-64 Swinnerton-Dyer polynomial, 0.46 s
against 2.1 s for its whole factorisation. On a knapsack lattice the exact reduction is as fast (its Gram
determinants stay the size of the weights, while a 63-bit pass needs several rounds to reduce a 400-bit `μ`).

### `real`

`bigfloat` is MPFR's model on the library's `integer`: a value is NaN, ±∞, ±0, or `±m · 2^e` with `m` odd (so each
value has one representation and equality is that of the fields), and carries its precision, 1 to 2^31 − 1 bits. An
operation takes the precision of its result and a rounding mode: the five of IEEE 754 (ties to even, ties away,
toward zero, toward +∞, toward −∞) and MPFR's away from zero. Each result is the exact one rounded once: the product
is exact before its rounding, the quotient and the square root are computed to `p + 1` bits with a sticky bit (the
remainder's), and a sum whose smaller term lies more than `p + 3` bits below the larger keeps of it only its leading
bits and a sticky bit, so that an addend 2^1000000 times smaller costs nothing. The special values follow IEEE 754
(`∞ − ∞`, `0 · ∞`, `0 / 0` and `√−x` are NaN; `x / 0` is an infinity; an exact zero sum is +0 but −0 toward −∞).
The position of the leading bit is held within ±2^61, so exponent sums never overflow `std::int64_t`; a result past
it throws `std::range_error` rather than giving an infinity, since a precision chosen per value has no fixed
largest number to overflow to.

The decimal conversions are correctly rounded. Reading `d · 10^k` is exact while `10^|k|` is small against the
precision (a product, or one division with a sticky bit); farther out, Ziv's loop computes `10^|k|` by squarings
rounded in a known direction to a working precision, which brackets the result, and doubles the working precision
until both ends of the bracket round to the same value. Writing takes the leading digit's position from the leading
bit's, `⌊(t + 1/2) · log10 2⌋` corrected by one either way, and as many digits as a read-back needs, `⌈p · log10 2⌉ +
1`, or as asked, rounded in the mode, through the same machinery. The conversion from `double` is exact (its bits
decoded by `std::bit_cast`, so during compilation too), the one to `double` rounds to nearest even with the
subnormals and the overflow to an infinity.

The arithmetic is checked by the fuzzer against an exact reference (the result computed on fractions and rounded by
the definition of the mode) and against mpmath's `libmp` in the four modes it shares.

The elementary functions (`real/functions.hpp`: `pi`, `log_two`, `exp`, `log`) are correctly rounded by Ziv's
strategy on proven brackets. A bracket is computed at a working precision 16 bits past the result's: every step is
rounded toward the bound it serves, a truncated series is completed by a bound of its tail, and functions are applied
where they are monotonic. When both bounds round to the same value, that is the exact value's rounding (rounding is
monotonic); otherwise the working precision grows by half. The loop ends because the values are transcendental
(Lindemann), the exact cases (`exp(0)`, `log(1)`) answered first, and a tiny `x` gives `e^x` as `1 + x` rounded. π
is Chudnovsky's series by binary splitting, whose alternating partial sums bracket it; ln 2 is
`18 · atanh(1/26) − 2 · atanh(1/4801) + 8 · atanh(1/8749)`; `exp` reduces `x = k · ln 2 + r`, halves `r` about
`√p / 2` times, sums Taylor's series and squares back; `log` reduces `x = 2^e · y` with `y` in `[3/4, 3/2)`, takes
`y' = y^(1/2^s)` by `s ≈ √p / 4` square roots (rounded toward each bound; none when `y` is near 1, where the exact
`(y − 1) / (y + 1)` is already small) and sums `2^(s + 1) · atanh((y' − 1) / (y' + 1))`, `z = 1 − 2 / (y' + 1)`
bounded from `y'`'s bounds. The series run in fixed point on integers (a product and a shift, or a division by a
small integer, each rounded toward its bound), several times cheaper than rounded floating-point operations, which
keeps `exp` and `log` at 53 bits within Clang's default constant-evaluation budget. One loop, not a template, serves
every function, so its retry is one branch to test. The fuzzer compares them with mpmath at the result's precision
plus 100 bits, more near 1, bracketed by a unit either way. Measured: at 53 bits 16 µs against mpmath's 4 µs; at
10 000 bits `exp` 9 ms and `log` 11 ms against 4 ms and 7 ms, π at 100 000 bits 0.022 s against 0.035 s (although
mpmath caches its constants, which a constexpr function cannot).

The trigonometric functions reduce `x = k · π/2 + r` with π/2 bracketed to the working precision plus `k`'s bits (so
the reduction of a large argument is exact up to the bracket, MPFR's way, and the cost grows with the argument's
exponent: past 2^(2^24), `std::range_error`), and take `±sin r` or `±cos r` by the quadrant `k mod 4`. `sin` and `cos`
of `|r| < 1` come together from `t = 1 − cos(r / 2^k)` (its alternating series, the tail below the first term left
out), doubled `k` times by `t ↦ 2t (2 − t)`, increasing and free of cancellation near 0; then `cos r = 1 − t` and
`sin r = √(t (2 − t))`. A bracket of `r` that holds 0 (x within the bracket of a multiple of π/2) bounds `cos` above
by 1; `tan` is the quotient of the brackets, unbounded while the divisor's holds 0, which Ziv's loop then refines.
`atan` uses `π/2 − atan(1/x)` past 1, halvings `t ↦ t / (1 + √(1 + t²))` in fixed point (integer square roots
rounded toward each bound) and the alternating series. A tiny argument on the result's grid gives `x ∓ δ` (or
`1 − δ` for `cos`) rounded directly, `δ` far below a quarter of the last place. Measured at 10 000 bits: `sin` 8 ms
against mpmath's 4 ms, `atan` 15 ms against 5 ms. Both `atan` and `log` lean on the integer square root, Zimmermann's
recursive one from 2048 bits (7 times faster than Newton's iteration from the leading word at 20 000 bits).

The inverse and hyperbolic functions are built on those brackets, each argument formed free of cancellation and
monotonic in the input, so that its bounds give the result's. `asin x = atan(x / √(1 − x²))` and
`acos x = atan(√(1 − x²) / x)` (`π − acos |x|` below 0) take `1 − x² = (1 − x)(1 + x)`, exactly +0 at 1 (`1 − x`
rounded downward would be −0, and its root −0, a division by which flips the sign of ∞). `sinh`, `cosh` and `tanh`
come from `E = e^x`: `(E ∓ 1/E) / 2` and `1 − 2 / (e^(2x) + 1)`, the working precision raised by the bits that a
small `x` cancels. `asinh`, `acosh` and `atanh` are `ln y` (halved for `atanh`) with `y − 1` formed as
`x + x² / (1 + √(1 + x²))`, `d + √(d (d + 2))` (`d = x − 1`) and `2x / (1 − x)`; past `2^(working / 2)`, `y` lies within
a unit of `2x`'s last place and `x²` is not formed. The logarithm takes a bracket of `y` in one pass, the square
roots of each bound side by side. A tiny argument is settled as for `sin`; `tanh` of `|x| ≥ p + 4` is `±1` moved
toward zero by far less than a unit. At 10 000 bits, against mpmath: `asin` 14 ms (6), `acos` 15 ms (6), `sinh` and
`tanh` 9 ms (4), `asinh` and `acosh` 11 ms (7), `atanh` 3.7 ms (6).

The special functions (`real/special.hpp`) use the same loop on their own brackets. `erf(x) = 2x/√π · e^(−x²) · M(x²)`,
`M(y) = Σ (2y)^n / (1 · 3 ⋯ (2n + 1))`, a series of positive terms summed in fixed point (no cancellation however
large `x`); its upper bound stops at a term of 1 unit, which exceeds the tail because the terms stay above half of 1
while the next ratio exceeds 1/2 (`ln t_n` is concave). Past `x² ≥ p + 3` the result is ±1 nudged toward 0.
`erfc(x)` is `1 + erf(|x|)` below 0, `1 − erf(x)` with `2x²` more bits for moderate `x`, and past `x² ≥ point + 16`
the asymptotic series `e^(−x²) / (x√π) Σ (−1)^n (2n − 1)!! / (2x²)^n`, whose remainder is below the first term
left out, summed until a term of 1 unit. `Γ(x)` for `x > −2 (N + 1)` is `Γ(z) / (x (x + 1) ⋯ (x + m − 1))`,
`z = x + m ≥ 2 (N + 1)`, and `ln Γ(z)` Stirling's series to `N ≈ (p + 25) / 5` terms, plus the term `N + 1`, which
bounds the remainder for real `z`; the coefficients `B_2k / (2k (2k − 1))` come from the tangent numbers (integers,
Brent and Harvey's recurrence), and each term from the previous one by their exact ratio over `z²`, below 1, so
that the fixed point's errors shrink (computing `z^(1 − 2k)` alone loses it below the point, where `|B_2k|` is
huge). Below `−2 (N + 1)` it is the reflection `π / (sin(πx) Γ(1 − x))`, `sin(πx) = ±2 sin(πr/2) cos(πr/2)` with
`r = x − n` exact. At a positive integer `n`, `(n − 1)!` is exact while `m (bit_width(m) − 4) ≤ p`
(`m = n − 1`): beyond, its odd part has more than `p + 1` bits, so it is not a rounding boundary and the loop ends.
Elsewhere the loop relies, as MPFR does, on Γ, `erf` and `erfc` not being dyadic, nor a midpoint of two, at a dyadic
argument that is not an exact case. The balls of `erf` and `erfc` bound the derivative by `5/4 · e^(−μ²)`; Γ's ball
above 0, where Γ is convex, holds its largest value at an end and its least above `2 Γ(μ) − max(Γ(μ − r), Γ(μ + r))`
(the least's point and its reflection about μ both lie in the ball); below 0 the reflection in balls, a ball holding 0 indeterminate (the reflection of a
ball across 0 would recurse). The fuzzer checks them against mpmath at `p + 100` bits widened by 256 units, mpmath
not promising their directed roundings.

`ln |Γ(x)|` is the same Stirling sum, `ln(Γ(z) / √(2π)) + ln(√(2π) / |x (x + 1) ⋯ (x + m − 1)|)` (one logarithm
besides `ln z`), and far below 0 `ln(π / |sin(πx)|) − ln Γ(1 − x)`: without the exponential it never leaves the range,
and its working precision passes the bits of `z ln z` only when a shift may cancel it.
`ψ(x) = ψ(z) − Σ_{i < m} 1 / (x + i)` with `ψ(z) = ln z − 1/(2z) − Σ B_2k / (2k z^(2k))`, the same tangent numbers
over `4^k (4^k − 1)`, and far below 0
`ψ(1 − x) − π cot(πx)`, `cot(πr) = (1 − 2s²) / (2sc)` from the half angle's sine `s` and cosine `c`. Their balls rest
on `ψ' > 0` between the poles: ψ increases, so its ball holds ψ at the ends; `ln |Γ|` is convex, so its ball is
bounded as Γ's above 0, by its ends and `2 f(μ) − max f(μ ± r)`, without ψ (bounding it through Γ's ball would widen
it past use below 0, where the reflection's sine spans a large interval). The fuzzer checks the ball of `ln |Γ|` at
the zero of ψ too, its minimum, which no end shows. The fuzzer bounds mpmath's `loggamma` and `digamma` by 256 units and an absolute
`2^(16 − work) (1 + x²)`, their error being absolute near their zeros.

Writing these found a fault in `bigfloat`'s sum: an operand whose last bit lay below the cut was truncated to a sticky
bit even when its leading bit sat next to the other's, so that `1 − x` for a long `x` near 1 lost the bits that made up
the whole result. The truncation now requires the smaller operand's leading bit two places down (then
`|a ± b| > |a| / 2`), and the fuzzer draws such operands, longer and lower, nearly cancelling.

Balls (`ball`) carry a proven error bound through a computation, Arb's way: a midpoint of the requested precision and
a radius of 32 bits, every operation of the radius rounded upward. A sum and a product round the midpoint once, to
nearest, and add half a unit of its last place unless the rounding was exact, which the exponents tell, the
mantissas being odd: an exact product keeps the sum of the factors' exponents, an exact sum of unequal exponents the
lesser one, a sum of equal exponents is exact when both mantissas fit (otherwise the term is kept: wider, never
wrong); so exact arithmetic stays exact, at half the cost of the two directed roundings that the quotient and the
square root still take (their distance, 0 when exact, joins the radius). Then the propagated radii join:
`|m| s + |n| r + r s` for a product, `(|m| s + |n| r) / (|n| (|n| − s))` for a quotient. A function takes its correctly rounded value at the midpoint, half
a unit of its last place, and the radius times a bound of `|f'|` over the ball, computed at 32 bits from the ball's
smallest or largest magnitude (`e^(m + r)`, `1 / (m − r)`, `1 / (1 + μ²)`, `1 / √(1 − M²)`, `cosh M`, …); `tan` is the
quotient of the sine's and cosine's balls. A ball that meets a pole or leaves a domain (a divisor holding 0, a
logarithm reaching 0, an arcsine reaching ±1) gives the indeterminate ball, NaN ± ∞; the square root of a ball
reaching below 0 encloses `[0, √(m + r)]`. `contains` and `overlaps` compare `|x − y| + b` with a bound at 64 bits,
rounded outward then inward, and in rationals only when that cannot decide. The fuzzer checks every result against
exact values (the operations, at the corners and the midpoints of the operands' balls) and mpmath's bounds (the
functions, at the ends, the midpoint and an interior point), the radius of an exact operand within two units of the
last place, and an indeterminate answer only where a domain or a pole allows it.

The Python binding (`algebraical.real`) wraps them in `BigFloat` and `Ball`. A value crosses as a tuple (kind, sign,
magnitude, exponent, precision), a ball as two, so that the extension holds no Python type of its own; the operations
and functions go through one entry point each for floats and balls, named by a string, and release the GIL past 1024
bits, for an argument past `2^±4096` (the circular functions' reduction takes as many bits of π), and always for the
special functions. A Python number becomes a `BigFloat` exactly when it is an `int`, a `float` or a dyadic fraction (at 53 bits at
least), and a `Ball` encloses any rational at the requested precision; comparisons and hashing agree with `int`,
`float` and `Fraction`, a non-dyadic fraction compared exactly.

### Later layers, in order

1. `ntheory`, its second part: segmented sieves (ECM, the quadratic sieve, discrete logarithms and primitive roots are
   in).
2. `poly` (the dense type, Kronecker's substitution, division and pseudo-division, the
   subresultant and the multimodular GCD and resultant, the square-free decomposition, factorisation over GF(p) with
   Newton's division, over Z (Zassenhaus, then van Hoeij) and Q, roots over GF(p), rational roots and real root
   isolation by continued fractions (Vincent, Akritas and Strzeboński) with Abbott's quadratic refinement, real
   algebraic numbers with exact comparison, arithmetic by resultants, powers and real roots, complex roots by Aberth's
   iteration proven by inclusion disks, and complex algebraic numbers are in), and sparse multivariate polynomials with exact division, Zippel's sparse
   GCD, Buchberger's Gröbner bases and the multivariate factorisation over Z, Q and GF(p) by Wang's lifting, his
   leading coefficients precomputed over Z, the GCD over a small prime field by Brown's dense interpolation over an
   extension chosen at run time (`fq`), F4 modulo a word prime in graded orders, and over Q by the multimodular
   method, its result proven, and FGLM's change of order for lex. After those: a faster proof, and the bivariate factorisation first over small prime
   fields (Lee's lifting from bivariate factors, which split far less often than univariate images).
3. `matrix`: the dense type over Z, Q and GF(p), Bareiss's and the multimodular determinant, the modular Hermite
   form, the rank, the reduced row echelon form, the kernel, the inverse, the solution of systems, the characteristic
   polynomial (multimodular over Z and Q), the Hermite and Smith forms, exact LLL and LLL with a floating-point pass
   are in; next, the polynomials' modular GCD and products by number-theoretic transforms.
4. `real`: more special functions (Bessel's functions, the incomplete gamma function), and Γ at low precision faster
   (binary floats with a precision chosen per value, the IEEE rounding modes, the four operations, the square
   root, the conversions, π, ln 2, `exp`, `log`, the trigonometric and hyperbolic functions and their inverses, Γ,
   `ln |Γ|`, ψ, `erf` and `erfc`, correctly rounded, midpoint-radius balls, and their Python binding, `BigFloat` and `Ball`, are
   in).

## The constexpr contract

Every algorithm is meant to run **during compilation** as well as at run time, from the same code:

- Every function and member function is `constexpr` (or a `constexpr` template). `consteval` only for helpers that
  exist only at compile time (`freeze`).
- Storage is `std::vector`, `std::array`, `std::string`/`std::string_view`, `std::optional`, `std::span` and
  `std::pair`. **Not** `std::map`, `std::set`, `std::unordered_*`, `std::deque`, `std::list`, `std::function`,
  `std::shared_ptr`, `std::unique_ptr`, iostreams, `<random>`, `<chrono>` or threads in the algorithms. None of them is
  usable in a C++20 constant expression.
- No `static` or `thread_local` variables, no `reinterpret_cast`, no `goto`, no virtual dispatch in the algorithms, and
  no uninitialised locals (C++20 constant evaluation refuses them).
- **Wide arithmetic.** The double-limb product and quotient use `unsigned __int128` where the compiler has it (GCC
  and Clang on 64-bit targets), which is usable in constant expressions. Elsewhere (MSVC), a portable form on 32-bit
  halves serves both contexts. A run-time-only fast path (an intrinsic, a carry chain) may be chosen behind
  `std::is_constant_evaluated()`, and its result must be identical to the portable form's. The tests check both
  forms against each other.
- Randomness (probabilistic primality tests, random bases, Pollard's walks) comes from `algebraical::splitmix64` with an
  explicit seed. Every result is a pure function of the input and the seed, on every platform.
- Errors are exceptions thrown from `constexpr` code, each a standard type or derived from one:
  `algebraical::division_by_zero` (a `std::domain_error`) for a division by zero of any kind, `std::domain_error` for
  another value outside a function's domain (a negative square root, a composite modulus where a field is needed, a
  non-unit pivot), `std::invalid_argument` for an argument of the wrong form (malformed text, a base outside
  `[2, 36]`, shapes that do not fit, LLL's `δ` outside `(1/4, 1)`, more coefficients than a field's degree, the
  quadratic sieve's parameters given directly and too small; `factor` itself never throws it), `std::out_of_range` for
  a value that does not fit a target type, `std::length_error` for a size past what a `std::vector` can hold. An
  exception reached during compilation is a compile error that carries the message.
- The computations whose time has no useful bound, factorisation and discrete logarithms (and what is built on them:
  the totient, the divisors, orders and primitive roots), lattice reduction, the factorisation of integer and rational
  polynomials, their real and complex roots and the GCD in several variables, take a `stop_flag`, LogicAL's
  convention: a pointer to a `std::atomic<bool>` that another thread may set, null by default and then never read.
  They poll it between units of work (a factor, a curve of ECM and each batch of primes or of giant steps inside one, a
  polynomial of the sieve and each column of its elimination, a step of Pollard's rho; a step of LLL; each prime tried,
  Hensel step, subset of Zassenhaus and round of van Hoeij; each node of the real isolation and each refinement; each
  point of Aberth's iteration and of its radii; each prime, evaluation point and pseudo-remainder step of the
  multivariate GCD, and each term of an exact division in several variables; each refinement of an algebraic number's
  ball), one function holding the only branch, and throw `algebraical::stopped` when it is set. The Python binding
  runs such a call past 100 bits (40 for the logarithm; past 16 coefficients or 256 bits for a polynomial, 64 entries
  or 256 bits for a lattice, 16 terms or a total degree of 64 for the multivariate GCD and the exact division, past
  1024 bits of precision for roots, past degree 16 or 1024 bits, a coefficient's or the precision's, for the ball or
  the text of an algebraic number, and for a comparison of two whose intervals do not already part) on a thread of its
  own and polls the signal handlers from the calling one, so Ctrl-C stops it.
- A value that must survive into the program is frozen with `algebraical::freeze<[] { … }>()` into a `std::array` of
  limbs, from which an `integer` can be rebuilt at run time.
- Each layer's tests hold `static_assert`s that compute a non-trivial result at compile time, beside its run-time
  tests. For `integer`: 100!, a Miller–Rabin round on 2⁸⁹ − 1, a GCD of Fibonacci numbers, a radix
  round trip. Each fits the compilers' default limits of constant evaluation (Clang's 2²⁰ steps), with a margin.

## Conventions

SciForge's `CONVENTIONS.md` applies: include guards named from the path (`ALGEBRAICAL_INTEGER_INTEGER_HPP`),
`lower_snake_case` everywhere, `CamelCase` template parameters, macros rare and `ALGEBRAICAL_`-prefixed, Doxygen on every
public entity (`\brief`, `\param`, `\return`, `\throws`; a `\file` paragraph per header), comments that state
constraints rather than history, and no process codes in delivered files.

Limbs are `algebraical::limb` (`std::uint64_t`); sizes and bit counts are `std::size_t`; exponents are `std::uint64_t`.

## Quality bar

- **Tests:** SciForge's harness (`<sciforge/test/framework.hpp>`), one `tests/test_<layer>_<topic>.cpp` per topic,
  100 % coverage on every dimension (lines, functions, regions, branches), under Clang and GCC, ASan and UBSan.
- **Comparative fuzzing:** each layer has a driver, `fuzz/<layer>_driver.cpp`, that reads operations on standard
  input in a plain text format and writes the results on standard output. Each also has a Python campaign,
  `fuzz/<layer>.py`, that generates random and adversarial operands, runs the driver and the oracle, and compares
  them. The adversarial operands are sizes on either side of every algorithm threshold, limbs of all ones, powers of
  two plus or minus one, and divisors that force the quotient correction. A disagreement prints the seed and the
  shrunk instance. A campaign skips with a message, never a false green, when its oracle is absent. Answers that have
  certificates are checked against them: `g` divides both operands and `s·a + t·b = g`, `q·b + r = a` with
  `|r| < |b|`, and a factorisation multiplies back to its input into primes.
- **Benchmarks:** `benchmarks/bench_<layer>.cpp` through `<sciforge/bench.hpp>`, reported by `sciforge.bench`. The
  native head-to-head runs against GMP, Boost.Multiprecision and FLINT where they are installed. Benchmarks inform;
  they never gate.
