# Exact grade-filtered polynomial packing

## Origin and scope

This implements a finite exactification of the shifted-tripling degeneration in [OpenAI's October 2 upper-bound manuscript, Section 4](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex). It specializes to h=1, with a=2 or a=7 in the executable. It also corresponds to the one-source case of the primal packing in [Rafael Pass, Matrix Multiplication from Polynomial Packings, Theorem 3.1](https://arxiv.org/abs/2610.28627v2). The proof below is an independent coefficient argument. This is not the full balanced matrix multiplication algorithm or a new exponent bound.

## Exactification by a conserved grade

Let the left input have length a, the right input length b=a+2, and their ordinary convolution length L=2a+1. Index coordinates from zero. In one variable, retain:
- the products x_i y_0 at output i;
- x_i y_(a-i) at output a, summed over i;
- x_i y_(a+1) at output a+1+i.

Here 0<=i<a. The right coefficients 1..a form the middle block. The retained map is the paper's weight-zero target (up to the middle coordinate convention). The full convolution includes additional unwanted products from middle input coefficients.

In k variables, the ordinary componentwise convolution has support z_t=x_t+y_t, with no carries or wrap. Define the grade of a right coefficient to be the number of coordinates in 1..a, and the grade of an output to be the number of coordinates equal to a. A middle output necessarily comes from a middle right input, because the two outer input blocks cannot reach a. Consequently its middle-position set is contained in the right input's middle-position set.

Let Y_m be the right input restricted to grade m, and let Pi_m keep only output grade m. The two sets must be identical whenever their cardinalities agree. Therefore the exact target is

    sum_{m=0}^k Pi_m (X * Y_m).

This removes all degeneration errors without evaluating or dividing by a formal parameter, using exact degree selection. Equivalently it extracts the matching coefficient from the graded polynomial product. It is not the same as replacing a degeneration by one unfiltered convolution. It needs no interpolation over epsilon, although separate grade convolutions still cost money.

## Finite-field realization and hybrid selection

For L dividing p-1, the separable length-L Fourier transform in each variable evaluates the multivariate convolution without wrap (each maximum degree is L-1). We reuse the transformed left input, transform only the grade-m right input, multiply L^k spectral pairs, and perform a partial inverse transform only along prefixes that can reach grade m. The reference forward transform skips input subtrees whose remaining grade is impossible. This prunes zero-input branches and unused outputs; all transforms and decoding remain real arithmetic costs.

The direct target has (3a)^k input-dependent bilinear products. Grade m has C(k,m)(2a)^(k-m) a^m such products and C(k,m)(2a)^(k-m) outputs. The convolution path has L^k input-dependent products for that grade, excluding scalar-weight products in the transforms. Thus one may use convolution only for grades where L^k is smaller, and direct exact contraction for the others. No assertion is made that this is lower than the rank of the best grouped matrix product, or faster than Streaming.

The formula for this hybrid bilinear budget is

    sum_{m=0}^k min(C(k,m)(2a)^(k-m) a^m, (2a+1)^k).

Unlike uniform interpolation on all grades, this avoids spending a full convolution on grades that have a cheap direct evaluation. It retains the whole output; it does not prune valid coefficients.

## Executed reference evidence

BabyBear p=2013265921; L=5 and 15, roots checked for exact order. 71 exhaustive one-coordinate basis pairs, 24 random or all-max-residue pairs across complete grade extraction, 4 larger cases with selected packed grades, all exact against an independent retained-monomial oracle. For the latter, every output outside the selected grades is also checked to be zero. Reproduce with `node experiments/graded-packing.mjs`.

| a | k | output elements | direct bilinear products | hybrid bilinear products | packed grades |
|---:|---:|---:|---:|---:|---|
| 2 | 1 | 5 | 6 | 6 | none |
| 2 | 2 | 25 | 36 | 36 | none |
| 2 | 3 | 125 | 216 | 216 | none |
| 2 | 4 | 625 | 1296 | 1296 | none |
| 2 | 5 | 3125 | 7776 | 7776 | none |
| 2 | 6 | 15625 | 46656 | 46656 | none |
| 2 | 7 | 78125 | 279936 | 272045 | 2 |
| 2 | 8 | 390625 | 1679616 | 1543362 | 2, 3 |
| 7 | 1 | 15 | 21 | 21 | none |
| 7 | 2 | 225 | 441 | 441 | none |
| 7 | 3 | 3375 | 9261 | 8520 | 1 |
| 7 | 4 | 50625 | 194481 | 161275 | 1, 2 |
| 7 | 5 | 759375 | 4084101 | 2913731 | 1, 2 |

The counts are analytic, not timings or total scalar arithmetic. Dense Fourier transforms can cost far more than the saved products. The matched-sector grouped matrix algorithms from the earlier experiment can also beat the direct monomial budget. This work isolates an exactification mechanism that will be useful when testing balanced and multivariate packings, but it is not a claim of ZKP acceleration.

## Next step

Measure a matched direct baseline and the graded candidate with compact, pruned transforms. A finite crossover in bilinear products is only a necessary test for this candidate, not a sufficient performance result. Investigate primal/dual compositions and sparse transform reuse before pursuing larger bases.
