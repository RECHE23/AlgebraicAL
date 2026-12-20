# Benchmarks

`make bench` builds `benchmarks/bench_integer.cpp` and reports each case's median, interquartile range and minimum
(`tools/bench_report.py`). `make compete` builds `benchmarks/compete/integer_runner.cpp` with each of GMP,
Boost.Multiprecision and FLINT that CMake finds, and prints the medians side by side (`benchmarks/compete/report.py`).
Benchmarks inform; they never gate.

## Integer layer against CPython

CPython 3.14's `int` (30-bit digits, Karatsuba multiplication, Lehmer GCD, division and radix conversion by
halves in `_pylong` for huge values), timed by `timeit` on the same operand sizes.

One run on the development workstation (Ryzen 5 2600, Linux, GCC 15 `-O3` via CMake's Release, 2026-12-20,
AlgebraicAL's columns rerun after Toom-4 and the 128-bit kernels; CPython's from 2026-12-19); operands are random, of
n 64-bit limbs, the dividend of 2n. Medians.

| n limbs | mul | CPython | div 2n / n | CPython | gcd | CPython | to decimal | CPython | from decimal | CPython |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.28 µs | 1.2 µs | 0.69 µs | 2.1 µs | 4.5 µs | 4.9 µs | 1.6 µs | 1.5 µs | 0.73 µs | 1.0 µs |
| 64 | 3.6 µs | 15.1 µs | 6.1 µs | 24.3 µs | 31.1 µs | 34 µs | 11.3 µs | 18.4 µs | 5.1 µs | 8.3 µs |
| 256 | 36 µs | 137 µs | 66 µs | 283 µs | 288 µs | 354 µs | 113 µs | 277 µs | 52 µs | 105 µs |
| 1024 | 285 µs | 1.24 ms | 613 µs | 2.58 ms | 3.12 ms | 5.0 ms | 960 µs | 2.15 ms | 453 µs | 1.05 ms |
| 4096 | 2.19 ms | 11.5 ms | 5.25 ms | 22.9 ms | 26.8 ms | 73 ms | 8.24 ms | 20.0 ms | 3.86 ms | 9.8 ms |

`factorial(10000)`: 0.83 ms (CPython's `math.factorial`: 2.43 ms).

What the table says:

- **Products** are four to five times CPython's speed at every size: 64-bit limbs, Karatsuba from 32 limbs, Toom-3
  (evaluated at 0, ±1, 2, ∞, interpolated by Bodrato's sequence) from 128 and Toom-4 (at 0, ±1, ±2, 3, ∞) from 400.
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
| mul | 1 | 8 ns | 6 ns | 8 ns | 7 ns | 1.20 |
| sqr | 1 | 6 ns | 6 ns | 8 ns | 7 ns | 0.96 |
| div | 1 | 49 ns | 18 ns | 26 ns | 82 ns | 2.68 |
| gcd | 1 | 78 ns | 81 ns | 107 ns | 68 ns | 0.97 |
| to_decimal | 1 | 173 ns | 65 ns | 68 ns | 80 ns | 2.68 |
| from_decimal | 1 | 48 ns | 38 ns | 52 ns | 50 ns | 1.27 |
| mul | 4 | 35 ns | 18 ns | 22 ns | 45 ns | 1.88 |
| sqr | 4 | 35 ns | 15 ns | 19 ns | 45 ns | 2.33 |
| div | 4 | 169 ns | 48 ns | 56 ns | 317 ns | 3.55 |
| gcd | 4 | 1.1 µs | 648 ns | 691 ns | 1.8 µs | 1.72 |
| to_decimal | 4 | 470 ns | 164 ns | 171 ns | 647 ns | 2.87 |
| from_decimal | 4 | 154 ns | 104 ns | 135 ns | 152 ns | 1.48 |
| mul | 16 | 226 ns | 142 ns | 148 ns | 263 ns | 1.59 |
| sqr | 16 | 151 ns | 90 ns | 97 ns | 243 ns | 1.68 |
| div | 16 | 551 ns | 199 ns | 210 ns | 1.3 µs | 2.77 |
| gcd | 16 | 5.4 µs | 3.1 µs | 3.1 µs | 7.7 µs | 1.77 |
| to_decimal | 16 | 1.8 µs | 833 ns | 859 ns | 5.0 µs | 2.14 |
| from_decimal | 16 | 629 ns | 407 ns | 491 ns | 579 ns | 1.54 |
| mul | 64 | 2.9 µs | 1.4 µs | 1.4 µs | 2.7 µs | 2.01 |
| sqr | 64 | 1.9 µs | 981 ns | 986 ns | 2.7 µs | 1.97 |
| div | 64 | 5.0 µs | 1.7 µs | 1.7 µs | 10.5 µs | 2.86 |
| gcd | 64 | 30.6 µs | 16.5 µs | 16.5 µs | 43.5 µs | 1.86 |
| to_decimal | 64 | 14.1 µs | 4.6 µs | 4.6 µs | 65.0 µs | 3.07 |
| from_decimal | 64 | 4.3 µs | 2.4 µs | 2.8 µs | 3.6 µs | 1.77 |
| mul | 256 | 29.7 µs | 12.8 µs | 13.5 µs | 25.3 µs | 2.33 |
| sqr | 256 | 19.7 µs | 8.5 µs | 8.7 µs | 25.2 µs | 2.31 |
| div | 256 | 54.3 µs | 21.3 µs | 22.1 µs | 119.2 µs | 2.54 |
| gcd | 256 | 272.0 µs | 172.7 µs | 172.7 µs | 307.0 µs | 1.57 |
| to_decimal | 256 | 138.0 µs | 29.8 µs | 30.1 µs | 1.02 ms | 4.63 |
| from_decimal | 256 | 43.7 µs | 17.0 µs | 18.2 µs | 34.3 µs | 2.58 |
| mul | 1024 | 228.0 µs | 95.0 µs | 94.7 µs | 238.1 µs | 2.40 |
| sqr | 1024 | 165.8 µs | 63.3 µs | 63.5 µs | 237.9 µs | 2.62 |
| div | 1024 | 494.7 µs | 178.6 µs | 179.1 µs | 1.90 ms | 2.77 |
| gcd | 1024 | 2.80 ms | 1.45 ms | 1.45 ms | 2.65 ms | 1.93 |
| to_decimal | 1024 | 1.03 ms | 232.1 µs | 232.1 µs | 16.00 ms | 4.43 |
| from_decimal | 1024 | 387.6 µs | 123.5 µs | 128.5 µs | 472.3 µs | 3.14 |
| mul | 4096 | 1.79 ms | 645.1 µs | 641.9 µs | 2.17 ms | 2.77 |
| sqr | 4096 | 1.30 ms | 473.9 µs | 473.1 µs | 2.16 ms | 2.75 |
| div | 4096 | 4.33 ms | 1.33 ms | 1.25 ms | 31.47 ms | 3.25 |
| gcd | 4096 | 23.81 ms | 10.63 ms | 10.37 ms | 35.39 ms | 2.24 |
| to_decimal | 4096 | 7.58 ms | 1.95 ms | 1.95 ms | 255.83 ms | 3.89 |
| from_decimal | 4096 | 3.25 ms | 946.3 µs | 1.01 ms | 6.60 ms | 3.44 |
| mul | 16384 | 16.30 ms | 3.07 ms | 3.10 ms | — | 5.30 |
| sqr | 16384 | 12.17 ms | 2.02 ms | 2.03 ms | — | 6.02 |
| div | 16384 | 34.83 ms | 8.00 ms | 7.53 ms | — | 4.35 |
| to_decimal | 16384 | 61.80 ms | 14.90 ms | 14.00 ms | — | 4.15 |
| from_decimal | 16384 | 24.86 ms | 7.03 ms | 6.98 ms | — | 3.54 |
| factorial_10000 |  | 694.2 µs | 197.7 µs | 188.0 µs | — | 3.51 |

What it says:

- **GMP and FLINT** (whose `fmpz` runs on GMP's `mpn`) lead by 1.5 to 3.5 times up to 4096 limbs (the decimal
  output 4 to 4.5): their kernels are hand-written assembly (`mul_1`, `addmul_1`, `submul_1` with `mulx` and
  `adcx`/`adox`), where AlgebraicAL's are portable C++ that every compiler also evaluates during compilation; a
  128-bit accumulator in `mul_1` and `addmul_1`, a one-pass schoolbook square and Toom-4 narrowed the product's
  gap at 4096 limbs from 3.2 times to 2.8. At 16384 limbs it is 4.5–6 times: GMP's FFT and its Toom-6 and Toom-8
  lead there, where AlgebraicAL's own Schönhage–Strassen (from 12000 limbs) only matches Toom-3, its pointwise
  products running on the same portable kernels; it gains with size (1.5 times Toom-3 at 65536 limbs). The radix
  conversions and the division follow the product.
- **One-limb operations** are within 1 to 3 times GMP's: an `integer` holds two limbs inside the object, so a result
  below 2^128 allocates nothing (the GCD and the product of one-limb values match GMP's, which reuses an `mpz_t`'s
  storage). Before that, with a `std::vector` allocated for each result, they cost 3 to 5 times GMP's.
- **Boost.Multiprecision's `cpp_int`**, the other portable header-only library, matches AlgebraicAL's products up to
  1024 limbs and trails at 4096 (no Toom-3); it is slower for the division (3 times at 1024 limbs, 6 at 4096) and
  for decimal output (15 times at 1024, 30 at 4096); its GCD leads at 1024 limbs, where AlgebraicAL still runs
  Lehmer's algorithm, and trails at 4096, past AlgebraicAL's switch to half-GCD.
- The GCD trails GMP's by 1.7 to 2.6 times at every size from 4 limbs; half-GCD past 700 limbs brought it from 4.6
  times at 4096 limbs to 2.6, the gap of the products it rests on.
