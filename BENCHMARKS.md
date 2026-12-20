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
| mul | 1 | 8 ns | 7 ns | 8 ns | 6 ns | 1.21 |
| sqr | 1 | 18 ns | 7 ns | 8 ns | 6 ns | 2.74 |
| div | 1 | 50 ns | 20 ns | 26 ns | 79 ns | 2.52 |
| gcd | 1 | 78 ns | 85 ns | 106 ns | 65 ns | 0.92 |
| to_decimal | 1 | 172 ns | 64 ns | 68 ns | 79 ns | 2.67 |
| from_decimal | 1 | 39 ns | 39 ns | 51 ns | 45 ns | 1.01 |
| mul | 4 | 36 ns | 18 ns | 22 ns | 42 ns | 2.06 |
| sqr | 4 | 49 ns | 15 ns | 19 ns | 41 ns | 3.27 |
| div | 4 | 160 ns | 48 ns | 53 ns | 308 ns | 3.32 |
| gcd | 4 | 1.1 µs | 651 ns | 675 ns | 1.7 µs | 1.71 |
| to_decimal | 4 | 482 ns | 166 ns | 167 ns | 613 ns | 2.90 |
| from_decimal | 4 | 116 ns | 105 ns | 132 ns | 147 ns | 1.10 |
| mul | 16 | 250 ns | 141 ns | 144 ns | 231 ns | 1.77 |
| sqr | 16 | 204 ns | 90 ns | 101 ns | 231 ns | 2.28 |
| div | 16 | 557 ns | 200 ns | 221 ns | 1.3 µs | 2.78 |
| gcd | 16 | 5.4 µs | 3.1 µs | 3.3 µs | 7.9 µs | 1.73 |
| to_decimal | 16 | 1.9 µs | 840 ns | 855 ns | 5.0 µs | 2.25 |
| from_decimal | 16 | 521 ns | 411 ns | 506 ns | 572 ns | 1.27 |
| mul | 64 | 3.1 µs | 1.4 µs | 1.5 µs | 2.7 µs | 2.18 |
| sqr | 64 | 2.2 µs | 984 ns | 1.0 µs | 2.7 µs | 2.24 |
| div | 64 | 5.2 µs | 1.7 µs | 1.8 µs | 9.9 µs | 2.98 |
| gcd | 64 | 30.6 µs | 16.8 µs | 16.8 µs | 45.7 µs | 1.82 |
| to_decimal | 64 | 14.4 µs | 4.7 µs | 4.7 µs | 64.2 µs | 3.06 |
| from_decimal | 64 | 4.2 µs | 2.5 µs | 2.8 µs | 3.6 µs | 1.71 |
| mul | 256 | 30.3 µs | 13.3 µs | 13.1 µs | 25.0 µs | 2.28 |
| sqr | 256 | 22.7 µs | 8.7 µs | 8.7 µs | 25.0 µs | 2.60 |
| div | 256 | 56.0 µs | 22.0 µs | 22.1 µs | 112.7 µs | 2.55 |
| gcd | 256 | 271.4 µs | 176.9 µs | 173.0 µs | 295.1 µs | 1.53 |
| to_decimal | 256 | 145.4 µs | 30.6 µs | 29.9 µs | 977.3 µs | 4.75 |
| from_decimal | 256 | 51.4 µs | 17.2 µs | 18.2 µs | 37.1 µs | 2.99 |
| mul | 1024 | 258.2 µs | 94.5 µs | 94.5 µs | 247.3 µs | 2.73 |
| sqr | 1024 | 192.3 µs | 63.4 µs | 63.4 µs | 247.0 µs | 3.03 |
| div | 1024 | 543.2 µs | 178.1 µs | 179.2 µs | 1.67 ms | 3.05 |
| gcd | 1024 | 2.93 ms | 1.45 ms | 1.45 ms | 2.75 ms | 2.02 |
| to_decimal | 1024 | 1.05 ms | 233.0 µs | 233.5 µs | 15.53 ms | 4.50 |
| from_decimal | 1024 | 423.2 µs | 124.0 µs | 128.3 µs | 438.7 µs | 3.41 |
| mul | 4096 | 2.17 ms | 677.6 µs | 684.6 µs | 2.10 ms | 3.21 |
| sqr | 4096 | 1.60 ms | 524.5 µs | 474.6 µs | 2.09 ms | 3.04 |
| div | 4096 | 4.83 ms | 1.46 ms | 1.27 ms | 25.92 ms | 3.30 |
| gcd | 4096 | 24.74 ms | 11.14 ms | 10.46 ms | 35.90 ms | 2.22 |
| to_decimal | 4096 | 8.79 ms | 1.94 ms | 1.95 ms | 247.63 ms | 4.52 |
| from_decimal | 4096 | 3.83 ms | 952.0 µs | 1.02 ms | 6.59 ms | 4.02 |
| mul | 16384 | 16.79 ms | 3.07 ms | 3.29 ms | — | 5.46 |
| sqr | 16384 | 12.85 ms | 2.02 ms | 2.08 ms | — | 6.36 |
| div | 16384 | 39.65 ms | 7.54 ms | 7.64 ms | — | 5.26 |
| to_decimal | 16384 | 67.83 ms | 14.35 ms | 14.20 ms | — | 4.73 |
| from_decimal | 16384 | 32.11 ms | 6.71 ms | 7.15 ms | — | 4.78 |
| factorial_10000 |  | 785.1 µs | 189.8 µs | 188.8 µs | — | 4.14 |

What it says:

- **GMP and FLINT** (whose `fmpz` runs on GMP's `mpn`) lead by 1.5 to 4 times up to 4096 limbs: their kernels are
  hand-written assembly (`mul_1`, `addmul_1`, `submul_1` with `mulx` and `adcx`/`adox`), where AlgebraicAL's are
  portable C++ that every compiler also evaluates during compilation. At 16384 limbs the gap is 5–6 times: GMP's
  FFT and its Toom-4 to Toom-8 lead there, where AlgebraicAL's own Schönhage–Strassen (from 12000 limbs) only
  matches its Toom-3, its pointwise products running on the same portable kernels; it gains with size (1.5 times
  Toom-3 at 65536 limbs). The radix conversions and the division follow the product.
- **One-limb operations** are within 1 to 3 times GMP's: an `integer` holds two limbs inside the object, so a result
  below 2^128 allocates nothing (the GCD and the product of one-limb values match GMP's, which reuses an `mpz_t`'s
  storage). Before that, with a `std::vector` allocated for each result, they cost 3 to 5 times GMP's.
- **Boost.Multiprecision's `cpp_int`**, the other portable header-only library, matches AlgebraicAL's products up to
  1024 limbs and trails at 4096 (no Toom-3); it is slower for the division (3 times at 1024 limbs, 6 at 4096) and
  for decimal output (15 times at 1024, 30 at 4096); its GCD leads at 1024 limbs, where AlgebraicAL still runs
  Lehmer's algorithm, and trails at 4096, past AlgebraicAL's switch to half-GCD.
- The GCD trails GMP's by 1.7 to 2.6 times at every size from 4 limbs; half-GCD past 700 limbs brought it from 4.6
  times at 4096 limbs to 2.6, the gap of the products it rests on.
