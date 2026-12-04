# Projective grade packing and explicit-spectrum cost floor

## Scope

Continuation of [grade-filtered packing](graded-packing.md), for the h=1 specialization of the October 2 shifted-tripling construction. The related public [finite Fourier checkpoint](https://github.com/Aevumist/finite-fourier-lab/blob/e9559f4e9416898c91a38e33c3960c27fc7472c3ddbb70a130de36833a7c8cd5/CHECKPOINT.md) does not establish a reusable saving recursion for cyclic NTT. We use exact small transforms with charged logical arithmetic; no cross-repository dependency.

## Projective evaluation and normalization

Let a>=2, L=2a+1, n=L-2, p=2013265921. If n divides p-1, evaluate both input polynomials at zero, all n-th roots, and infinity (the leading coefficient in their respective degree bounds). Their product evaluations give the first and last coefficients c_0,c_(2a) and the cyclic root evaluations. The inverse for j=1..n takes the normalized root inverse at j mod n; subtract c_0 at j=n and c_(2a) at j=1, because 2a=n+1. Endpoint output rows are copies. This requires n-th, not L-th, roots.

For input grade m, an endpoint node forces an outer coordinate. A spectrum tuple with fewer than m interior nodes is therefore structurally zero. The exact live point count is

    p_m = sum_{j=m}^k binomial(k,j)n^j 2^(k-j).

The cyclic grid instead has p_m=L^k. Both grids use identical grade projection. Joint recursive grade propagation saves no arithmetic in this schedule: at a fixed raw prefix, distinct global grades require distinct residual grades. Measured logical ledgers agree for joint and independent propagation.

For the projective inverse I=B D, D has entries 1/n on root columns and 1 on endpoint columns. Absorb D into the left forward matrix before tensoring; the new inverse uses unnormalized root coefficients while endpoint corrections remain unchanged. The cyclic case uses uniform D. Every resulting scalar multiplication is charged. The actual shifted bilinear table is verified coefficientwise before evaluation.

## Executed costs

Charges: one unit per field addition, negation, nontrivial constant multiplication, or point product. Copies, indexing, table preparation and memory traffic are excluded. The direct selected control uses d products and d-q additions for q outputs; this is an arithmetic control, not a globally optimal circuit or a CPU timing model. The complete hybrid includes the direct complement. All candidates match an independent retained-monomial oracle.

| a | k | packed grades | direct selected ops | cyclic independent | cyclic joint | projective | shifted projective | shifted complete hybrid / direct complete |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 2 | 7 | 2, 3 | 284928 | 10767284 | 10767284 | 4589510 | 3855573 | 8.412 |
| 2 | 8 | 2, 3 | 1662976 | 61439684 | 61439684 | 26586078 | 22075017 | 7.876 |
| 8 | 3 | 1 | 11520 | n/a | n/a | 460130 | 447143 | 20.161 |
| 8 | 4 | 1, 2 | 440832 | n/a | n/a | 17101080 | 16192383 | 28.156 |

No tested complete hybrid saves logical arithmetic. This is a negative result for these explicit spectral routes; point-count improvements alone do not justify a native port.

## Restricted-model floor

Take nonempty positive grades G. Let d_m=binomial(k,m)(2a)^(k-m)a^m, q_m=d_m/a^m and p_m as above. The model separately computes the live left and grade-specific right linear evaluation forms, materializes their products, and decodes through the projected inverse on formal independent spectral product coordinates. It allows arbitrary encoder and decoder sharing, but not elimination of spectral products by identities specific to actual operands, changing nodes, or a different bilinear map.

For positive m, live right evaluation forms are projectively distinct. In the projective grid, support distinguishes endpoint positions and choices; each interior coordinate can be middle in a supported monomial. Varying that digit between 1 and 2 recovers the corresponding root by a coefficient ratio. Different grades have disjoint support. The cyclic grid has the same ratio argument without endpoints. Left forms are distinct by endpoint support and exponent-0/1 ratios. Every live form involves at least two input coefficients, since a>=2 and positive grades require at least one interior coordinate. Each such distinct form requires at least one arithmetic gate, even with shared intermediates. Left and right are independent inputs.

The union of left forms has size U=p_min(G), by nested projective supports (or identical cyclic supports). Every live spectral product occurs in a projected inverse output: choose m of its interior positions for middle output digits, the same endpoint output at each endpoint position, and any nonmiddle interior output at other interior positions. The relevant coefficients are nonzero. The cyclic inverse is dense. A decoder on formal spectral inputs with p=sum p_m used input coordinates and q=sum q_m output coordinates must have at least p-q binary combining gates. In its dependency graph each binary gate can merge at most two components, unary scalings merge none, and every used input belongs to a component containing an output.

Hence the model costs at least

    U + 3 sum p_m - sum q_m

and the possible saving versus direct is at most

    sum_{m in G} (2 d_m - 3 p_m) - p_min(G).

For fixed minimum grade include every higher grade with positive credit. This optimizes over all nonempty positive-grade subsets; the executable verifies the optimizer by exhaustive enumeration for k<=10. A nonpositive upper saving excludes the model at that size, even with idealized encoders and decoder sharing. Grade zero alone needs L^k>(2a)^k products; it is not included in the positive-grade screen. No bound is claimed for a different route involving grade zero.

| a | grid | first k in 1..20 not excluded | grades at that k |
|---:|---|---|---|
| 2 | cyclic | 11 | 3, 4 |
| 2 | projective | 11 | 3, 4 |
| 7 | cyclic | 5 | 1, 2 |
| 8 | projective | 5 | 1, 2 |

A non-excluded case is not an actual saving or a practical allocation. This is not a general arithmetic lower bound, a tensor-rank lower bound, or a claim about the full 9/4 construction. The argument is not peer reviewed or formally verified.

## Reproduction

Run `node experiments/projective-grade-packing.mjs`. Executed 88 basis input pairs, 15 dense/boundary pairs, 4 larger complete hybrid pairs across variants, 1213 small-grid live-form distinctness and decoder-use checks, and 8144 subset-budget comparisons. Results: [projective-grade-packing.json](../results/projective-grade-packing.json).

## Decision

Retain the exactification tools but reject these materialized spectral routes as native candidates at the measured sizes. The next attempt must change the object computed (balanced primal/dual packings or a jointly fused consumer), not merely tune dense decoding constants. No Rust runtime changes, CPU speedup, or proof acceleration follows.
