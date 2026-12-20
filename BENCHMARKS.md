# Benchmarks

`make bench` builds `benchmarks/bench_integer.cpp` and reports each case's median, interquartile range and minimum
(`tools/bench_report.py`). `make compete` builds `benchmarks/compete/integer_runner.cpp` with each of GMP,
Boost.Multiprecision and FLINT that CMake finds, and prints the medians side by side (`benchmarks/compete/report.py`).
Benchmarks inform; they never gate.

## Integer layer against CPython

CPython 3.14's `int` (30-bit digits, Karatsuba multiplication, Lehmer GCD, division and radix conversion by
halves in `_pylong` for huge values), timed by `timeit` on the same operand sizes.

One run on the development workstation (Ryzen 5 2600, Linux, GCC 15 `-O3` via CMake's Release, 2026-12-19); operands are
random, of n 64-bit limbs, the dividend of 2n. Medians.

| n limbs | mul | CPython | div 2n / n | CPython | gcd | CPython | to decimal | CPython | from decimal | CPython |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.35 µs | 1.2 µs | 0.74 µs | 2.1 µs | 4.9 µs | 4.9 µs | 1.7 µs | 1.5 µs | 0.75 µs | 1.0 µs |
| 64 | 4.5 µs | 15.1 µs | 7.9 µs | 24.3 µs | 33.5 µs | 34 µs | 11.3 µs | 18.4 µs | 5.1 µs | 8.3 µs |
| 256 | 45 µs | 137 µs | 103 µs | 283 µs | 305 µs | 354 µs | 117 µs | 277 µs | 54 µs | 105 µs |
| 1024 | 422 µs | 1.24 ms | 836 µs | 2.58 ms | 3.87 ms | 5.0 ms | 1.02 ms | 2.15 ms | 481 µs | 1.05 ms |
| 4096 | 2.5 ms | 11.5 ms | 5.7 ms | 22.9 ms | 52.7 ms | 73 ms | 8.9 ms | 20.0 ms | 4.2 ms | 9.8 ms |

`factorial(10000)`: 0.91 ms (CPython's `math.factorial`: 2.43 ms).

What the table says:

- **Products** are three to four times CPython's speed at every size: 64-bit limbs, Karatsuba from 32 limbs and
  Toom-3 (evaluated at 0, ±1, 2, ∞, interpolated by Bodrato's sequence) from 128.
- **Division** leads at every size, by four times at 4096 limbs: Knuth's algorithm D below 32 limbs of divisor or
  quotient, division by halves (as GMP's divide-and-conquer division) beyond, whose cost is a product's times a
  logarithm. CPython 3.12 and later also divide huge integers by halves (`_pylong`), in Python.
- **GCD** matches CPython's at 16 and 64 limbs and leads beyond (1.4 times at 4096). Each Lehmer matrix, found from
  62 leading bits with one division per step, is applied in one pass over both remainders, each new limb accumulated
  in one 128-bit sum. A matrix gains 29 bits, so half-GCD (subquadratic) is the next step; at small sizes, the
  scalar steps (28 cycles each) dominate.
- **Conversion to and from decimal** leads from 64 limbs, by about two times at large sizes: by chunks of 19 digits
  while short, then by halves, dividing by (or multiplying by) the powers 10^(19·2^i), whose cost is that of the
  division (or the product) times a logarithm.

## Integer layer against GMP, FLINT and Boost.Multiprecision

`make compete` on devbox 201 (Intel Core i7-9700T, 8 vCPU, Ubuntu 24.04, GCC 14 `-O3`, 2026-12-20): GMP 6.3.0, FLINT
3.0.1 and Boost 1.83 from Ubuntu's packages; 7 samples per case, medians. `vs gmp` is AlgebraicAL's time over GMP's:
above 1, GMP is faster.

| operation | limbs | algebraical | gmp | flint | boost | vs gmp |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| mul | 1 | 8 ns | 6 ns | 8 ns | 6 ns | 1.31 |
| sqr | 1 | 18 ns | 6 ns | 7 ns | 6 ns | 2.80 |
| div | 1 | 47 ns | 18 ns | 25 ns | 78 ns | 2.55 |
| gcd | 1 | 79 ns | 81 ns | 105 ns | 66 ns | 0.98 |
| to_decimal | 1 | 168 ns | 65 ns | 66 ns | 75 ns | 2.58 |
| from_decimal | 1 | 39 ns | 38 ns | 52 ns | 49 ns | 1.02 |
| mul | 4 | 39 ns | 19 ns | 21 ns | 42 ns | 2.00 |
| sqr | 4 | 49 ns | 16 ns | 18 ns | 42 ns | 3.06 |
| div | 4 | 167 ns | 47 ns | 52 ns | 344 ns | 3.53 |
| gcd | 4 | 1.1 µs | 700 ns | 691 ns | 1.8 µs | 1.61 |
| to_decimal | 4 | 442 ns | 180 ns | 170 ns | 656 ns | 2.46 |
| from_decimal | 4 | 116 ns | 107 ns | 136 ns | 177 ns | 1.08 |
| mul | 16 | 274 ns | 145 ns | 148 ns | 232 ns | 1.89 |
| sqr | 16 | 191 ns | 93 ns | 95 ns | 237 ns | 2.06 |
| div | 16 | 599 ns | 204 ns | 206 ns | 1.3 µs | 2.94 |
| gcd | 16 | 5.6 µs | 3.1 µs | 3.1 µs | 8.0 µs | 1.79 |
| to_decimal | 16 | 1.8 µs | 879 ns | 876 ns | 5.0 µs | 2.01 |
| from_decimal | 16 | 535 ns | 432 ns | 535 ns | 645 ns | 1.24 |
| mul | 64 | 3.5 µs | 1.5 µs | 1.5 µs | 2.7 µs | 2.39 |
| sqr | 64 | 2.2 µs | 1.0 µs | 1.1 µs | 2.7 µs | 2.18 |
| div | 64 | 5.7 µs | 1.7 µs | 1.8 µs | 9.9 µs | 3.36 |
| gcd | 64 | 32.8 µs | 16.4 µs | 17.7 µs | 45.6 µs | 2.00 |
| to_decimal | 64 | 13.7 µs | 5.0 µs | 5.0 µs | 64.8 µs | 2.72 |
| from_decimal | 64 | 4.2 µs | 2.6 µs | 2.9 µs | 4.0 µs | 1.66 |
| mul | 256 | 35.4 µs | 13.4 µs | 12.8 µs | 26.7 µs | 2.64 |
| sqr | 256 | 22.9 µs | 8.7 µs | 8.6 µs | 25.8 µs | 2.62 |
| div | 256 | 62.6 µs | 21.9 µs | 21.4 µs | 119.9 µs | 2.86 |
| gcd | 256 | 305.0 µs | 175.5 µs | 173.5 µs | 295.5 µs | 1.74 |
| to_decimal | 256 | 143.9 µs | 30.0 µs | 32.1 µs | 969.1 µs | 4.79 |
| from_decimal | 256 | 51.1 µs | 17.1 µs | 18.2 µs | 34.9 µs | 2.99 |
| mul | 1024 | 282.6 µs | 94.9 µs | 96.9 µs | 238.0 µs | 2.98 |
| sqr | 1024 | 190.5 µs | 63.5 µs | 65.1 µs | 236.5 µs | 3.00 |
| div | 1024 | 593.9 µs | 178.6 µs | 177.8 µs | 1.76 ms | 3.32 |
| gcd | 1024 | 3.65 ms | 1.45 ms | 1.46 ms | 2.68 ms | 2.51 |
| to_decimal | 1024 | 1.08 ms | 232.6 µs | 231.9 µs | 15.01 ms | 4.63 |
| from_decimal | 1024 | 446.3 µs | 123.7 µs | 128.7 µs | 432.6 µs | 3.61 |
| mul | 4096 | 2.30 ms | 643.2 µs | 640.4 µs | 2.11 ms | 3.58 |
| sqr | 4096 | 1.58 ms | 475.3 µs | 477.8 µs | 2.10 ms | 3.33 |
| div | 4096 | 5.22 ms | 1.25 ms | 1.24 ms | 29.12 ms | 4.19 |
| gcd | 4096 | 58.25 ms | 10.45 ms | 10.40 ms | 35.38 ms | 5.58 |
| to_decimal | 4096 | 8.73 ms | 1.95 ms | 1.94 ms | 242.13 ms | 4.49 |
| from_decimal | 4096 | 3.87 ms | 951.0 µs | 1.01 ms | 6.49 ms | 4.07 |
| mul | 16384 | 17.97 ms | 3.09 ms | 3.07 ms | — | 5.82 |
| sqr | 16384 | 13.77 ms | 2.02 ms | 2.02 ms | — | 6.83 |
| div | 16384 | 43.24 ms | 7.56 ms | 7.51 ms | — | 5.72 |
| to_decimal | 16384 | 71.28 ms | 14.36 ms | 13.98 ms | — | 4.96 |
| from_decimal | 16384 | 30.78 ms | 6.74 ms | 6.99 ms | — | 4.57 |
| factorial_10000 |  | 822.1 µs | 186.7 µs | 186.8 µs | — | 4.40 |

What it says:

- **GMP and FLINT** (whose `fmpz` runs on GMP's `mpn`) lead by 1.5 to 3 times up to 4096 limbs: their kernels are
  hand-written assembly (`mul_1`, `addmul_1`, `submul_1` with `mulx` and `adcx`/`adox`), where AlgebraicAL's are
  portable C++ that every compiler also evaluates during compilation. At 16384 limbs GMP's FFT (Schönhage–Strassen)
  widens the gap to 5–6 times, beyond Toom-3's reach; the radix conversions and the division follow the product.
- **One-limb operations** are within 1 to 3 times GMP's: an `integer` holds two limbs inside the object, so a result
  below 2^128 allocates nothing (the GCD and the product of one-limb values match GMP's, which reuses an `mpz_t`'s
  storage). Before that, with a `std::vector` allocated for each result, they cost 3 to 5 times GMP's.
- **Boost.Multiprecision's `cpp_int`**, the other portable header-only library, matches AlgebraicAL's products up to
  1024 limbs and trails at 4096 (no Toom-3); it is slower for the division (3 times at 1024 limbs, 6 at 4096) and
  for decimal output (15 times at 1024, 30 at 4096), but its GCD leads from 1024 limbs (AlgebraicAL's Lehmer is
  quadratic; half-GCD is planned).
- The GCD trails GMP's subquadratic half-GCD by 1.5 times at 256 limbs and 4.6 at 4096.
