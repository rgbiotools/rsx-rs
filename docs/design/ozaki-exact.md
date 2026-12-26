# Exact slice arithmetic for association tests

The only matrix product in this analysis is the Gram matrix of a marker-by-individual depth table, and that product is already an integer. Re-running an Ozaki scheme on it does not help. The same splitting idea does apply to the association tests, where a probability is a ratio of integers that the current kernels evaluate in binary64. This note records what that generalisation is, what it costs on a CPU, and which pieces are machine-checked.

## The Gram is already an integer

A principal-component analysis forms \(G = X^{\mathsf T} X\) from marker depths. A typical contrast has a few dozen individuals; the shapes measured here are 40, 64, and 128. Depths are non-negative integers that fit in 16 bits, so each rank-1 update is an integer outer product. Accumulating those products in 64-bit registers is exact. On the tables below, the resulting entries also happened to be exact binary64 values, which is why a SIMD binary64 kernel agreed with the integer product bit for bit.

Ozaki scheme II rebuilds that same integer from several residue products and the Chinese Remainder Theorem (Ozaki, Uchino, and Imamura 2026; preprint arXiv:2504.08009). It is the algorithm that makes an integer matrix product run on INT8 tensor cores. On one core of an Intel Xeon Gold 6248R (3.0 GHz), in a release build, it does not beat the direct product:

| markers | individuals | binary64 SIMD | scalar `u64` | scheme II | scheme II / `u64` |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100000 | 40 | 23.7 ms | 54.0 ms | 369 ms | 6.8 |
| 20000 | 128 | 29.4 ms | 78.9 ms | 693 ms | 8.8 |
| 4096 | 64 | 1.86 ms | 4.76 ms | 29.0 ms | 6.1 |

Every one of those products was exact in binary64. A binary32 accumulator was exact on the two smaller shapes and was off by as much as \(4.7 \times 10^{4}\) on the \(10^{5} \times 40\) table, which is the expected overflow past \(2^{24}\). The paper's tensor-core figures, 7.4–9.8 TFLOPS on an RTX 4090 and 56.6–80.2 TFLOPS on a GH200, are the authors' measurements, not ours. This machine has no GPU. The device Gram still adds binary64 products with an atomic add, and the device Fisher and Bayes factor work in binary64.

Scheme I (Ozaki, Ogita, Oishi, and Rump 2012) splits a floating-point matrix so that each slice product is exact in working precision. The later integer-unit papers (Ootomo, Ozaki, and Yokota 2024; Uchino, Ozaki, and Imamura 2025) speed that split up on INT8 units. Those are different algorithms from the CRT scheme, and neither one is a faster CPU Gram for a 40-column depth matrix.

## Where a ratio of integers is being approximated

Fisher's exact test for a \(2 \times 2\) table (Fisher 1922, 1935) sums hypergeometric probabilities of every table at least as unlikely as the observed one. The implementation evaluates the observed probability from its deviance from the expected table and the Stirling corrections of the factorials, and walks outwards from there with the exact ratio of two neighbouring tables. A table counts when it is at most as likely as the observed one. Where rounding could hide which of the two is more likely, the ratio of their weights decides, formed in twice the precision. The default test reports a minimum of \(10^{-16}\). With `--correction none`, `signif` and `distrib` retain smaller representable probabilities.

The Bayes factor with a Beta prior is a ratio of beta functions, evaluated with logarithms and rising factorials in `rsxcore`. The elementary functions come from `rgsafemath-core`. For the uniform prior \(\mathrm{Beta}(1,1)\) the marginal does not include the binomial coefficient of the likelihood, so the factor still depends on the counts. The Yates chi-squared statistic (Yates 1934) is a short floating-point expression, and its p-value is an `erfc`. Benjamini–Hochberg adjustment (Benjamini and Hochberg 1995) is a rank scaling of whatever p-values it is given. Sharded table merges add integer counts.

The question for the association tests is how closely the binary64 calculation agrees with a single rounding of the rational result.

## Slices and residues, without a matrix

Two facts from that literature are enough, and neither one mentions a matrix.

A 64-bit limb, times a 64-bit factor, plus a 64-bit carry, is strictly less than \(2^{128}\). Indeed
\[
(2^{64}-1)^{2} + (2^{64}-1) = (2^{64}-1)\,2^{64} = 2^{128} - 2^{64}.
\]
The low and high halves of that sum are therefore an exact split: no rounding and no lost carry. The same counting bound says a nonempty product of \(s\)-bit slices fits in \(\mathrm{length} \times s\) bits, and fits in a \(w\)-bit word whenever \(\mathrm{length} \times s \le w\). This is the integer form of the error-free product split of Dekker (1971) and of the accurate dot-product theory of Ogita, Rump, and Oishi (2005). Once the sum is an integer, the compensated floating-point summation of Demmel and Hida (2004) is unnecessary for that sum.

Scheme II's reconstruction is the Chinese Remainder Theorem. If the moduli are pairwise coprime and two integers both lie strictly below their product and agree modulo every modulus, the two integers are equal. A reconstruction that meets the congruences and the range bound is the integer it claims to be.

Both statements are proved in Lean 4 with Mathlib, from the binomial recurrence and the existing CRT lemmas, with no unfinished proof. A SymPy suite checks the same bounds on concrete integers, checks that the scaled quotient used for rounding falls in \([2^{53}, 2^{55})\), rebuilds a product from the scheme II moduli, and checks the Fisher step and the two closed forms of the uniform Bayes factor.

## Fisher's probability as one rounding

The weight of a table with fixed margins is
\[
w(a) = \binom{\mathrm{row}_1}{a}\binom{N-\mathrm{row}_1}{\mathrm{col}_1-a}.
\]
The sum of the weights is \(\binom{N}{\mathrm{col}_1}\). Stepping the free cell by one multiplies by four positive integers and divides exactly:
\[
w(a+1) = w(a)\,\frac{(\mathrm{row}_1-a)(\mathrm{col}_1-a)}{(a+1)\,(d+1)},
\]
where \(d\) is the opposite cell. The identity is an equality in the natural numbers, so the division in the implementation is exact. The two-sided probability is the sum of the weights that do not exceed the observed weight, divided by the sum of all of them. That division is performed once.

The positive rational is rounded to binary64 in round-to-nearest, ties to even. Write \(b(\cdot)\) for the bit length. With
\[
k = 54 + b(\mathrm{den}) - b(\mathrm{num}),
\]
the scaled quotient \(q = \lfloor \mathrm{num}\cdot 2^{k} / \mathrm{den}\rfloor\) lies in \([2^{53}, 2^{55})\). One extra bit is the round bit. Anything below it, including a nonzero remainder, is sticky. A subnormal result shifts relative to the least subnormal unit \(2^{-1074}\). The tie between 0 and that unit, \(2^{-1075}\), rounds to 0. A ratio whose bit lengths already place it strictly below that tie returns 0, and one strictly above \(2^{1024}\) returns infinity.

Invalid margins return 1. The function `ozaki_exact::fisher_probability` returns the rounded quotient. The comparison uses `ozaki_exact::fisher_p_value` and `stats::fisher_exact`, which both apply the same reporting floor of \(10^{-16}\).

For equal groups of sizes 1 through 40, the two values differ in their last bits on 21,398 of 23,820 tables. Allowing the two group sizes to vary independently from 1 through 40 gives 670,674 differences in 739,600 tables. The largest relative difference in each set is \(1.491 \times 10^{-14}\).

The example `benchmark_ozaki_exact` times two groups of size \(n\), with \(n/2\) and \(n/5\) carriers. The tables give the shortest of seven runs per kernel, in microseconds per call, on an Intel Xeon Platinum 8358. The ratio divides the integer time by the binary64 time before rounding.

| \(n\) | binary64 Fisher | integer Fisher | ratio |
| ---: | ---: | ---: | ---: |
| 10 | 0.534 | 0.829 | 1.553 |
| 20 | 0.439 | 1.721 | 3.917 |
| 40 | 0.488 | 8.755 | 17.929 |
| 80 | 0.575 | 19.664 | 34.224 |
| 200 | 0.714 | 58.796 | 82.405 |

The integer kernel gives a single rounding of the probability. The commands use the faster binary64 calculation.

## Integer priors for the Bayes factor

For positive integers \(\alpha, \beta\), the beta-function ratio behind the Bayes factor is a ratio of rising factorials. The product \(\alpha(\alpha+1)\cdots(k+\alpha-1)\) is empty, and equals 1, when \(k = 0\). For the uniform prior this collapses to
\[
\frac{N+1}{(n_1+1)(n_2+1)}\cdot\frac{\binom{N}{K}}{\binom{n_1}{k_1}\binom{n_2}{k_2}},
\]
with \(K = k_1+k_2\) and \(N = n_1+n_2\), which is the same rational as the factorial form behind the floating-point kernel. A direct reduction of \(\mathrm{Beta}(2,3)\) on the counts “1 of 2” and “0 of 1” is \(21/20\).

Priors that are not integers in \(1,\ldots,4096\) return no value. Every such integer is an exact binary64 value. A Jeffreys prior \(\mathrm{Beta}(\tfrac12,\tfrac12)\) is outside this set and stays on the logarithm of the beta function.

The uniform integer kernel took less time at 10 and 20 individuals per group and more at 40, 80 and 200. The change is largest when the binomial coefficient no longer fits in 128 bits.

| \(n\) | Bayes factor from logarithms | integer Bayes factor | ratio |
| ---: | ---: | ---: | ---: |
| 10 | 0.844 | 0.344 | 0.407 |
| 20 | 0.698 | 0.675 | 0.968 |
| 40 | 0.661 | 1.342 | 2.029 |
| 80 | 0.633 | 45.057 | 71.124 |
| 200 | 0.630 | 229.612 | 364.175 |

The integer path walks the factorial. Its cost grows with both the number of factors and the number of limbs in each product. The logarithmic calculation took between 0.630 and 0.844 microseconds in these five cases.

## Chi-squared, FDR, and sharded counts

Write \(D\) for the product of the four margins, \(N\) for the number of observations and \(\Delta = |ad-bc|\). For positive margins the Yates statistic is \(N\,\max(2\Delta-N,0)^2/(4D)\). For every table with margins below 12 the rational and binary64 calculations agree after rounding. With present counts 9,045,414 and 2,988,579,416 in groups of 3,273,968,006 and 3,294,916,954 they differ by one unit in the last place. The rational evaluation took 1.992 to 2.580 microseconds and the binary64 expression about 3 to 4 nanoseconds. The p-value still requires an `erfc`.

Benjamini-Hochberg adjustment multiplies each p-value by the ratio of the test count to its rank and takes a running minimum. The multiplication and division can also round.

Count shards are vectors of natural numbers. Natural number addition is associative and commutative with identity zero. Checked 64-bit addition gives the same result when the sum fits and rejects overflow. Since all entries are nonnegative, every intermediate sum then fits too. The chunks that feed that reduction are cut on newlines. A chunk ends on a newline or at the end of the buffer, chunks are non-empty, and their concatenation is the whole buffer. TLC checked every newline mask of a buffer of length 5, and every parenthesization of vectors of length at most 3 with entries in \(\{0,1,2\}\): 32 distinct states, no counterexample. Floating-point addition is not a monoid, and the specification does not claim that it is.

## The logarithm of a rational

The log of a positive rational is the logarithm of its correctly rounded quotient. `ln_certified` of `rgsafemath-core` takes it: a table of 128 entries reduces the argument exactly to \(|r| \le 2^{-7}\), a short series follows (Tang 1990), and the double-double value is rounded once. The largest error that random searches found against values of 256 bits is 0.501 units in the last place. This is a measurement and not a proof, and the result is not a correctly rounded logarithm. For an argument in \([1, 2)\) the constant `LN_POLY_ABS_BOUND` of the C interface, \(6 \times 10^{-17}\), lies above this error.

Correctly rounded \(\ln\) is available from CRlibm (de Dinechin, Lauter, and Muller 2007; the library is Daramy-Loirat et al. 2006) and from CORE-MATH (Sibidanov, Zimmermann, and Glondu 2022). A correctly rounded binary64 `lgamma` has since been added to CORE-MATH and to glibc 2.43. Integer arguments of the association tests do not need it: the weight stays an integer until the one division at the end.

## What was checked

Lean 4.35 and Mathlib prove the 128-bit limb bound, the split identity, the slice-product bit bound, uniqueness of a CRT reconstruction for two moduli and for a pairwise-coprime list, and the exact Fisher step. The build finishes with no unfinished proof.

SymPy checks those bounds, the rounding window, CRT reconstruction on the scheme II moduli, exact division in the Fisher step, agreement of the factorial and binomial forms of the uniform Bayes factor, and the fraction \(21/20\).

TLC checks the newline partition and the natural-number reduction on the finite model above. The recorded run reports model checking completed with no error, 32 distinct states.

The logarithm is checked in `rgsafemath-core`, whose tests compare it with values of 256 bits at the arguments where random searches found its largest errors. A test here compares it with `libm` at 2048 points of \([1, 2)\).

## Limits of the checks

The device kernels use binary64. The measurements cover CPU kernels. Tests of the rounding step include the ties at \(2^{53}+1\) and \(2^{-1075}\) and the smallest positive subnormal. The Lean proofs cover the integer identities. The logarithm has an empirical error bound, and the TLC result covers the stated finite instance.

## References

Benjamini, Y., and Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B*, 57(1), 289–300.

Daramy-Loirat, C., Defour, D., de Dinechin, F., Gallet, M., Gast, N., Lauter, C., and Muller, J.-M. (2006). *CR-LIBM: A library of correctly rounded elementary functions in double-precision*. Technical report, École Normale Supérieure de Lyon.

de Dinechin, F., Lauter, C., and Muller, J.-M. (2007). Fast and correctly rounded logarithms in double-precision. *RAIRO — Theoretical Informatics and Applications*, 41, 85–102. https://doi.org/10.1051/ita:2007003

Dekker, T. J. (1971). A floating-point technique for extending the available precision. *Numerische Mathematik*, 18, 224–242.

Demmel, J., and Hida, Y. (2004). Accurate and efficient floating point summation. *SIAM Journal on Scientific Computing*, 25(4), 1214–1248. https://doi.org/10.1137/S1064827502407627

Fisher, R. A. (1922). On the interpretation of \(\chi^{2}\) from contingency tables, and the calculation of P. *Journal of the Royal Statistical Society*, 85(1), 87–94.

Fisher, R. A. (1935). The logic of inductive inference. *Journal of the Royal Statistical Society*, 98(1), 39–82.

Ogita, T., Rump, S. M., and Oishi, S. (2005). Accurate sum and dot product. *SIAM Journal on Scientific Computing*, 26(6), 1955–1988. https://doi.org/10.1137/030601818

Ootomo, H., Ozaki, K., and Yokota, R. (2024). DGEMM on integer matrix multiplication unit. *The International Journal of High Performance Computing Applications*, 38(4), 297–313. https://doi.org/10.1177/10943420241239588

Ozaki, K., Ogita, T., Oishi, S., and Rump, S. M. (2012). Error-free transformations of matrix multiplication by using fast routines of matrix multiplication and its applications. *Numerical Algorithms*, 59(1), 95–118. https://doi.org/10.1007/s11075-011-9478-1

Ozaki, K., Uchino, Y., and Imamura, T. (2026). Ozaki scheme II: a GEMM-oriented emulation of floating-point matrix multiplication using an integer modular technique. *The International Journal of High Performance Computing Applications*. https://doi.org/10.1177/10943420261467787

Sibidanov, A., Zimmermann, P., and Glondu, S. (2022). The CORE-MATH project. In *29th IEEE Symposium on Computer Arithmetic (ARITH)*.

Tang, P. T. P. (1990). Table-driven implementation of the logarithm function in IEEE floating-point arithmetic. *ACM Transactions on Mathematical Software*, 16(4), 378–400. https://doi.org/10.1145/98267.98294

Uchino, Y., Ozaki, K., and Imamura, T. (2025). Performance enhancement of the Ozaki Scheme on integer matrix multiplication unit. *The International Journal of High Performance Computing Applications*, 39(3), 462–476. https://doi.org/10.1177/10943420241313064

Yates, F. (1934). Contingency tables involving small numbers and the \(\chi^{2}\) test. *Supplement to the Journal of the Royal Statistical Society*, 1(2), 217–235.
