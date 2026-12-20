# Benchmarks

`make bench` builds `benchmarks/bench_integer.cpp` and reports each case's median, interquartile range and minimum
(`tools/bench_report.py`). `make compete` builds `benchmarks/compete/integer_runner.cpp` with each of GMP,
Boost.Multiprecision and FLINT that CMake finds, and prints the medians side by side (`benchmarks/compete/report.py`).
Benchmarks inform; they never gate.

## Integer layer against CPython

CPython 3.14's `int` (30-bit digits, Karatsuba multiplication, Lehmer GCD, division and radix conversion by
halves in `_pylong` for huge values), timed by `timeit` on the same operand sizes.

One run on the development workstation (Ryzen 5 2600, Linux, GCC 15 `-O3` via CMake's Release, 2026-12-19; the GCD
column rerun on 2026-12-20, after half-GCD); operands are random, of n 64-bit limbs, the dividend of 2n. Medians.

| n limbs | mul | CPython | div 2n / n | CPython | gcd | CPython | to decimal | CPython | from decimal | CPython |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.35 µs | 1.2 µs | 0.74 µs | 2.1 µs | 4.7 µs | 4.9 µs | 1.7 µs | 1.5 µs | 0.75 µs | 1.0 µs |
| 64 | 4.5 µs | 15.1 µs | 7.9 µs | 24.3 µs | 32.1 µs | 34 µs | 11.3 µs | 18.4 µs | 5.1 µs | 8.3 µs |
| 256 | 45 µs | 137 µs | 103 µs | 283 µs | 292 µs | 354 µs | 117 µs | 277 µs | 54 µs | 105 µs |
| 1024 | 422 µs | 1.24 ms | 836 µs | 2.58 ms | 3.20 ms | 5.0 ms | 1.02 ms | 2.15 ms | 481 µs | 1.05 ms |
| 4096 | 2.5 ms | 11.5 ms | 5.7 ms | 22.9 ms | 29.4 ms | 73 ms | 8.9 ms | 20.0 ms | 4.2 ms | 9.8 ms |

`factorial(10000)`: 0.91 ms (CPython's `math.factorial`: 2.43 ms).

What the table says:

- **Products** are three to four times CPython's speed at every size: 64-bit limbs, Karatsuba from 32 limbs and
  Toom-3 (evaluated at 0, ±1, 2, ∞, interpolated by Bodrato's sequence) from 128.
- **Division** leads at every size, by four times at 4096 limbs: Knuth's algorithm D below 32 limbs of divisor or
  quotient, division by halves (as GMP's divide-and-conquer division) beyond, whose cost is a product's times a
  logarithm. CPython 3.12 and later also divide huge integers by halves (`_pylong`), in Python.
- **GCD** matches CPython's at 16 and 64 limbs and leads beyond (2.5 times at 4096). Below 700 limbs it runs
  Lehmer's algorithm: each matrix, found from 62 leading bits with one division per step, is applied in one pass over
  both remainders, each new limb accumulated in one 128-bit sum. Beyond, Möller's half-GCD (2008) reduces the pair's
  leading half recursively and applies the matrix to the low bits only, so its cost is a product's times a logarithm.
- **Conversion to and from decimal** leads from 64 limbs, by about two times at large sizes: by chunks of 19 digits
  while short, then by halves, dividing by (or multiplying by) the powers 10^(19·2^i), whose cost is that of the
  division (or the product) times a logarithm.

## Integer layer against GMP, FLINT and Boost.Multiprecision

`make compete` on devbox 201 (Intel Core i7-9700T, 8 vCPU, Ubuntu 24.04, GCC 14 `-O3`, 2026-12-20): GMP 6.3.0, FLINT
3.0.1 and Boost 1.83 from Ubuntu's packages; 7 samples per case, medians. `vs gmp` is AlgebraicAL's time over GMP's:
above 1, GMP is faster.

| operation | limbs | algebraical | gmp | flint | boost | vs gmp |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| mul | 1 | 8 ns | 6 ns | 8 ns | 6 ns | 1.32 |
| sqr | 1 | 17 ns | 6 ns | 8 ns | 6 ns | 2.67 |
| div | 1 | 46 ns | 19 ns | 25 ns | 80 ns | 2.45 |
| gcd | 1 | 88 ns | 81 ns | 104 ns | 66 ns | 1.08 |
| to_decimal | 1 | 171 ns | 64 ns | 66 ns | 77 ns | 2.66 |
| from_decimal | 1 | 40 ns | 40 ns | 51 ns | 47 ns | 1.00 |
| mul | 4 | 41 ns | 19 ns | 22 ns | 42 ns | 2.11 |
| sqr | 4 | 49 ns | 16 ns | 19 ns | 42 ns | 3.09 |
| div | 4 | 153 ns | 49 ns | 53 ns | 309 ns | 3.15 |
| gcd | 4 | 1.1 µs | 676 ns | 674 ns | 1.7 µs | 1.67 |
| to_decimal | 4 | 434 ns | 170 ns | 169 ns | 678 ns | 2.56 |
| from_decimal | 4 | 117 ns | 107 ns | 133 ns | 150 ns | 1.09 |
| mul | 16 | 272 ns | 146 ns | 145 ns | 234 ns | 1.86 |
| sqr | 16 | 195 ns | 92 ns | 95 ns | 235 ns | 2.12 |
| div | 16 | 550 ns | 203 ns | 205 ns | 1.3 µs | 2.70 |
| gcd | 16 | 5.5 µs | 3.1 µs | 3.1 µs | 7.9 µs | 1.76 |
| to_decimal | 16 | 1.7 µs | 854 ns | 849 ns | 5.1 µs | 2.04 |
| from_decimal | 16 | 533 ns | 425 ns | 494 ns | 568 ns | 1.25 |
| mul | 64 | 3.5 µs | 1.5 µs | 1.4 µs | 2.7 µs | 2.43 |
| sqr | 64 | 2.4 µs | 1.0 µs | 1.0 µs | 2.7 µs | 2.40 |
| div | 64 | 5.5 µs | 1.7 µs | 1.7 µs | 10.0 µs | 3.25 |
| gcd | 64 | 32.5 µs | 16.5 µs | 16.6 µs | 45.1 µs | 1.97 |
| to_decimal | 64 | 13.3 µs | 4.7 µs | 4.7 µs | 65.3 µs | 2.85 |
| from_decimal | 64 | 4.2 µs | 2.5 µs | 2.7 µs | 3.5 µs | 1.69 |
| mul | 256 | 34.6 µs | 12.8 µs | 12.8 µs | 25.7 µs | 2.70 |
| sqr | 256 | 24.6 µs | 8.5 µs | 8.5 µs | 24.9 µs | 2.91 |
| div | 256 | 64.3 µs | 21.4 µs | 21.4 µs | 116.4 µs | 3.01 |
| gcd | 256 | 295.9 µs | 172.6 µs | 173.7 µs | 292.8 µs | 1.71 |
| to_decimal | 256 | 148.5 µs | 29.9 µs | 30.8 µs | 973.8 µs | 4.96 |
| from_decimal | 256 | 53.7 µs | 17.1 µs | 18.7 µs | 33.6 µs | 3.14 |
| mul | 1024 | 283.6 µs | 94.5 µs | 96.7 µs | 231.5 µs | 3.00 |
| sqr | 1024 | 233.1 µs | 63.6 µs | 65.1 µs | 229.8 µs | 3.67 |
| div | 1024 | 657.1 µs | 178.5 µs | 178.2 µs | 1.72 ms | 3.68 |
| gcd | 1024 | 3.48 ms | 1.48 ms | 1.46 ms | 2.67 ms | 2.35 |
| to_decimal | 1024 | 1.26 ms | 237.5 µs | 232.7 µs | 15.19 ms | 5.30 |
| from_decimal | 1024 | 506.6 µs | 126.5 µs | 128.4 µs | 427.7 µs | 4.01 |
| mul | 4096 | 2.56 ms | 642.3 µs | 642.1 µs | 2.10 ms | 3.98 |
| sqr | 4096 | 1.86 ms | 475.0 µs | 474.0 µs | 2.09 ms | 3.91 |
| div | 4096 | 5.90 ms | 1.24 ms | 1.27 ms | 26.64 ms | 4.74 |
| gcd | 4096 | 26.94 ms | 10.41 ms | 10.38 ms | 36.21 ms | 2.59 |
| to_decimal | 4096 | 8.87 ms | 2.00 ms | 1.97 ms | 245.80 ms | 4.42 |
| from_decimal | 4096 | 3.96 ms | 991.5 µs | 1.01 ms | 6.45 ms | 3.99 |
| mul | 16384 | 17.95 ms | 3.16 ms | 3.34 ms | — | 5.68 |
| sqr | 16384 | 13.63 ms | 2.07 ms | 2.06 ms | — | 6.59 |
| div | 16384 | 43.24 ms | 7.63 ms | 7.64 ms | — | 5.67 |
| to_decimal | 16384 | 72.45 ms | 14.30 ms | 14.57 ms | — | 5.07 |
| from_decimal | 16384 | 31.31 ms | 6.74 ms | 7.15 ms | — | 4.64 |
| factorial_10000 |  | 825.0 µs | 189.1 µs | 191.4 µs | — | 4.36 |

What it says:

- **GMP and FLINT** (whose `fmpz` runs on GMP's `mpn`) lead by 1.5 to 4 times up to 4096 limbs: their kernels are
  hand-written assembly (`mul_1`, `addmul_1`, `submul_1` with `mulx` and `adcx`/`adox`), where AlgebraicAL's are
  portable C++ that every compiler also evaluates during compilation. At 16384 limbs GMP's FFT (Schönhage–Strassen)
  widens the gap to 5–6 times, beyond Toom-3's reach; the radix conversions and the division follow the product.
- **One-limb operations** are within 1 to 3 times GMP's: an `integer` holds two limbs inside the object, so a result
  below 2^128 allocates nothing (the GCD and the product of one-limb values match GMP's, which reuses an `mpz_t`'s
  storage). Before that, with a `std::vector` allocated for each result, they cost 3 to 5 times GMP's.
- **Boost.Multiprecision's `cpp_int`**, the other portable header-only library, matches AlgebraicAL's products up to
  1024 limbs and trails at 4096 (no Toom-3); it is slower for the division (3 times at 1024 limbs, 6 at 4096) and
  for decimal output (15 times at 1024, 30 at 4096); its GCD leads at 1024 limbs, where AlgebraicAL still runs
  Lehmer's algorithm, and trails at 4096, past AlgebraicAL's switch to half-GCD.
- The GCD trails GMP's by 1.7 to 2.6 times at every size from 4 limbs; half-GCD past 700 limbs brought it from 4.6
  times at 4096 limbs to 2.6, the gap of the products it rests on.
