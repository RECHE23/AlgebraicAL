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

`make compete` on devbox 201 (Intel Core i7-9700T, 8 vCPU, Ubuntu 24.04, GCC 14 `-O3`, 2026-12-19): GMP 6.3.0, FLINT
3.0.1 and Boost 1.83 from Ubuntu's packages; 7 samples per case, medians. `vs gmp` is AlgebraicAL's time over GMP's:
above 1, GMP is faster.

| operation | limbs | algebraical | gmp | flint | boost | vs gmp |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| mul | 1 | 24 ns | 7 ns | 8 ns | 7 ns | 3.65 |
| sqr | 1 | 35 ns | 6 ns | 8 ns | 7 ns | 5.36 |
| div | 1 | 75 ns | 18 ns | 24 ns | 79 ns | 4.11 |
| gcd | 1 | 196 ns | 83 ns | 107 ns | 69 ns | 2.37 |
| to_decimal | 1 | 183 ns | 65 ns | 68 ns | 75 ns | 2.80 |
| from_decimal | 1 | 68 ns | 38 ns | 52 ns | 44 ns | 1.76 |
| mul | 4 | 39 ns | 18 ns | 22 ns | 45 ns | 2.18 |
| sqr | 4 | 49 ns | 14 ns | 19 ns | 44 ns | 3.39 |
| div | 4 | 156 ns | 48 ns | 54 ns | 316 ns | 3.25 |
| gcd | 4 | 1.2 µs | 665 ns | 694 ns | 1.7 µs | 1.74 |
| to_decimal | 4 | 472 ns | 168 ns | 172 ns | 628 ns | 2.82 |
| from_decimal | 4 | 188 ns | 108 ns | 135 ns | 148 ns | 1.73 |
| mul | 16 | 230 ns | 146 ns | 148 ns | 262 ns | 1.58 |
| sqr | 16 | 199 ns | 93 ns | 97 ns | 262 ns | 2.14 |
| div | 16 | 587 ns | 203 ns | 210 ns | 1.3 µs | 2.89 |
| gcd | 16 | 5.6 µs | 3.1 µs | 3.2 µs | 7.7 µs | 1.78 |
| to_decimal | 16 | 1.7 µs | 855 ns | 860 ns | 5.0 µs | 2.04 |
| from_decimal | 16 | 689 ns | 417 ns | 508 ns | 591 ns | 1.65 |
| mul | 64 | 3.0 µs | 1.5 µs | 1.5 µs | 3.0 µs | 2.05 |
| sqr | 64 | 2.2 µs | 1.0 µs | 1.0 µs | 3.0 µs | 2.22 |
| div | 64 | 5.4 µs | 1.7 µs | 1.7 µs | 9.8 µs | 3.16 |
| gcd | 64 | 32.3 µs | 16.9 µs | 16.9 µs | 44.4 µs | 1.91 |
| to_decimal | 64 | 12.1 µs | 5.3 µs | 4.8 µs | 65.9 µs | 2.27 |
| from_decimal | 64 | 4.9 µs | 2.7 µs | 2.8 µs | 3.7 µs | 1.85 |
| mul | 256 | 29.2 µs | 13.2 µs | 13.3 µs | 28.5 µs | 2.21 |
| sqr | 256 | 23.3 µs | 9.0 µs | 8.8 µs | 28.4 µs | 2.57 |
| div | 256 | 55.1 µs | 22.5 µs | 22.0 µs | 109.5 µs | 2.45 |
| gcd | 256 | 291.8 µs | 195.6 µs | 177.9 µs | 298.3 µs | 1.49 |
| to_decimal | 256 | 139.1 µs | 36.4 µs | 30.9 µs | 994.1 µs | 3.82 |
| from_decimal | 256 | 47.2 µs | 22.1 µs | 18.7 µs | 34.5 µs | 2.14 |
| mul | 1024 | 256.6 µs | 117.0 µs | 98.3 µs | 262.5 µs | 2.19 |
| sqr | 1024 | 201.4 µs | 77.3 µs | 66.0 µs | 262.0 µs | 2.60 |
| div | 1024 | 548.0 µs | 209.7 µs | 184.5 µs | 1.75 ms | 2.61 |
| gcd | 1024 | 3.54 ms | 1.71 ms | 1.50 ms | 2.77 ms | 2.07 |
| to_decimal | 1024 | 1.02 ms | 285.4 µs | 240.7 µs | 15.76 ms | 3.58 |
| from_decimal | 1024 | 410.2 µs | 146.5 µs | 132.7 µs | 441.7 µs | 2.80 |
| mul | 4096 | 2.20 ms | 760.6 µs | 668.3 µs | 2.38 ms | 2.89 |
| sqr | 4096 | 1.71 ms | 560.1 µs | 491.9 µs | 2.38 ms | 3.05 |
| div | 4096 | 4.79 ms | 1.45 ms | 1.28 ms | 28.95 ms | 3.29 |
| gcd | 4096 | 50.60 ms | 10.99 ms | 10.70 ms | 36.94 ms | 4.60 |
| to_decimal | 4096 | 8.08 ms | 2.00 ms | 2.01 ms | 250.91 ms | 4.03 |
| from_decimal | 4096 | 3.56 ms | 973.0 µs | 1.04 ms | 6.64 ms | 3.66 |
| mul | 16384 | 16.47 ms | 3.17 ms | 3.18 ms | — | 5.19 |
| sqr | 16384 | 13.19 ms | 2.08 ms | 2.08 ms | — | 6.35 |
| div | 16384 | 38.73 ms | 7.81 ms | 7.87 ms | — | 4.96 |
| to_decimal | 16384 | 67.91 ms | 14.66 ms | 14.40 ms | — | 4.63 |
| from_decimal | 16384 | 28.77 ms | 6.97 ms | 7.20 ms | — | 4.13 |
| factorial_10000 |  | 788.9 µs | 193.9 µs | 193.7 µs | — | 4.07 |

What it says:

- **GMP and FLINT** (whose `fmpz` runs on GMP's `mpn`) lead by 1.5 to 3 times up to 4096 limbs: their kernels are
  hand-written assembly (`mul_1`, `addmul_1`, `submul_1` with `mulx` and `adcx`/`adox`), where AlgebraicAL's are
  portable C++ that every compiler also evaluates during compilation. At 16384 limbs GMP's FFT (Schönhage–Strassen)
  widens the gap to 5–6 times, beyond Toom-3's reach; the radix conversions and the division follow the product.
- **One-limb operations** cost 3 to 5 times GMP's: an `integer` owns a `std::vector`, allocated for each result,
  where an `mpz_t` reuses its storage. A small-value representation (one or two limbs inline) is the remedy.
- **Boost.Multiprecision's `cpp_int`**, the other portable header-only library, matches AlgebraicAL's products up to
  1024 limbs and trails at 4096 (no Toom-3); it is slower for the division (3 times at 1024 limbs, 6 at 4096) and
  for decimal output (15 times at 1024, 30 at 4096), but its GCD leads from 1024 limbs (AlgebraicAL's Lehmer is
  quadratic; half-GCD is planned).
- The GCD trails GMP's subquadratic half-GCD by 1.5 times at 256 limbs and 4.6 at 4096.
