# Finite shifted crossing and an explicit complementary-subspace construction

## Scope

This experiment implements the finite coefficient identity behind the [shifted crossing theorem](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/curvature.tex), using its [integral exterior-algebra proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/crossing-appendix.tex). It also derives a simpler finite two-cut construction and a cut-capacity obstruction for a restricted model of the paper's [six-party compression motif](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/compressor.tex).

The results are exact coefficient identities, flattening ranks and factor-map costs, not native runtime or full-proof improvements. The elementary construction is an independently derived finite alternative; no priority or optimality claim is made. The full asymptotically optimal crossing construction and the iterated network compressor are distinct goals. No cryptographic primitive, discrete-logarithm, curve, pairing, RSA, lattice assumption, trusted setup or change to proof parameters is introduced.

## 1. Execute the paper's integral crossing

Use doubled energy h2(I)=sum_{i in I}(2i+1). Enumerate nonempty labels I,J with h2<=H2 and exterior states alpha,beta with h2<=E2. For equal cardinality m set L=(h2(I)+h2(J))/2-1. A coefficient of the normally ordered product Y_I between two states can be calculated as a determinant of divided-derivative coefficients. The required creation modes include alpha minus beta; deletion modes include beta minus alpha. Additional modes must be deleted and recreated from the intersection. For each such choice the columns are ordered creations and deletions, with coefficients binom(i,j) and binom(-i-1,j). Multiply their determinant by the signed exterior action. Sum over intersection choices.

An independent direct normal-product expansion tests this rule on 648 label/state triples. It enumerates operator choices and signs rather than uses the determinant formula.

Extract the coefficient with shift s by summing multiplier indices l=0..L, weighted by (-1)^l binom(L,l). The two intermediate doubled energies are h2(beta)+h2(J)+2(s-l) and h2(beta)-h2(J)-2s+2l. Reversed order carries the supercommutator sign. Total energy is conserved, so the only nonzero blocks have the same state energy and label cardinality. The integral target coefficient is C_IJ times delta_alpha,beta, where C is the signed Pascal-minor determinant from the proof. The executable verifies this equality over integers, computes and checks the inverse of C modulo the field, and applies it on the I leg. Each resulting block is factored by exact rank-one elimination and reconstructed coefficient by coefficient. This is an actual finite restriction to identity wires, rather than a rank estimate based on state-count asymptotics. Small instances are also checked in characteristic two. The next construction is restricted to odd characteristic with n invertible.

BabyBear ranks:

| H2 | E2 | s | X dimension | Y dimension | original cut rank | first rank | second rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 0 | 3 | 4 | 12 | 6 | 7 |
| 6 | 6 | 0 | 5 | 6 | 30 | 19 | 15 |
| 8 | 8 | 0 | 8 | 9 | 72 | 52 | 36 |
| 10 | 10 | 0 | 12 | 13 | 156 | 121 | 87 |
| 12 | 12 | 0 | 17 | 18 | 306 | 252 | 181 |
| 14 | 14 | 0 | 23 | 24 | 552 | 473 | 348 |
| 16 | 16 | 0 | 32 | 33 | 1056 | 934 | 719 |
| 8 | 12 | -2 | 8 | 18 | 144 | 100 | 123 |
| 12 | 8 | 2 | 17 | 9 | 153 | 134 | 93 |

The finite factors include their actual nonzero entries and the cost of explicit outer-product reconstruction in the JSON. The fact that each cut rank is reduced does not imply that the complete contraction takes fewer operations; the cuts differ, and the sum must retain both terms.

## 2. Elementary complementary subspaces

Let T be two independent identity wires, with equal dimension n on all four terminals. On the aligned cut (i,a)|(j,b), T is the identity matrix of dimension n^2 and R_(i,a),(j,b)=delta_i,b delta_a,j is the swap matrix. On the crossed cut (i,b)|(j,a), T is still the identity, but R is vv^T, with v=vec(I_n). Write T=(T+R)-R. For k copies, split the binomial expansion by the number m of R factors:

    T_plus = sum_{|S|<=t} (-1)^|S| tensor_{r in S} R tensor_{r not in S}(T+R)
    T_minus = sum_{|S|>t} (-1)^|S| tensor_{r in S} R tensor_{r not in S}(T+R).

Their sum is exactly T^(tensor k), with no approximation or interpolation. On the aligned cut, diagonalize swap using symmetric and antisymmetric basis vectors, of dimensions s=n(n+1)/2 and a=n(n-1)/2. If j factors are antisymmetric, the eigenvalue of T_plus is zero for j>t and otherwise

    sum_{l=0}^{t-j} (-1)^l binom(k-j,l) 2^(k-j-l).

On the crossed cut, use the trace direction v and its trace-zero complement, of dimensions 1 and n^2-1. If j factors are trace directions, the eigenvalue of T_minus is

    sum_{l=t+1}^{j} (-1)^l binom(j,l) n^l (n+1)^(j-l).

The local dual bases are constructed explicitly (symmetric/antisymmetric half sums, and trace plus diagonal differences); all pairings and eigenrelations are checked. Multiply the local primal/dual basis factors and the above scalar eigenvalues. Omit a coordinate only if its eigenvalue is zero in the field. This gives actual rank factorizations without a dense rank search. The executable materializes their sparse coefficient tables and independently verifies the first term by expanding swap monomials. Reindex the second cut and check the complete identity, including the exact support of its zero coefficients.

| n | k | threshold | terminal dimension | original rank | first rank | second rank | explicit outer-product contributions |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0 | 2 | 4 | 3 | 1 | 10 |
| 2 | 2 | 0 | 4 | 16 | 9 | 7 | 100 |
| 2 | 3 | 1 | 8 | 64 | 54 | 10 | 1000 |
| 3 | 1 | 0 | 3 | 9 | 6 | 1 | 24 |
| 3 | 2 | 0 | 9 | 81 | 36 | 17 | 630 |
| 3 | 3 | 0 | 27 | 729 | 216 | 217 | 17226 |
| 3 | 3 | 1 | 27 | 729 | 540 | 25 | 16578 |
| 4 | 2 | 0 | 16 | 256 | 100 | 31 | 2192 |
| 4 | 3 | 0 | 64 | 4096 | 1000 | 721 | 115904 |

These are two different flattenings, not two stages of one low-rank matrix multiplication. In particular the original identity map is cheap: the factorized expansion is not a faster way to apply an identity. Its use would require a larger network where the two alternative layouts change the cost of contracting other factors.

Ignoring additional eigenvalue zeros, the two rank bounds divided by n^(2k) are binomial tails:

    Pr[Bin(k,(n-1)/(2n)) <= t]
    Pr[Bin(k,1/n^2) > t].

For n>=3 one may choose t/k strictly between these means. Both relative ranks then decay exponentially as k grows, by standard binomial tail bounds. This proves an elementary strict relative rank saving in both cuts, not the optimal asymptotic width tradeoff of the cited paper. The screen records exact field ranks and the support-only upper bounds for n=2,3,4,8 and k=1..16. Values outside the small executed profiles are analytic multiplicity evaluations, not materialized tensors or wall times.

## 3. Why one fixed width profile cannot implement the six-party saving

Use the paper's masses on supply edges AC,AM,CM,DN,BC,BN,CN,DM: q=(24,12,40,48,24,12,40,48)/93. For equal demand widths b_AB=b_CD=t, the demand energy is 4t^2. For a single exact restriction from the supply graph, every cut must have total supply width at least the demand width crossing that cut, by flattening rank.

Take the cuts A, B, ACM and ADM with nonnegative weights 4,4,3,3. Their weighted demand is 20t and the supply coefficient vector is ell=(7,4,3,3,7,4,3,3). Thus Cauchy--Schwarz gives

    sum_e c_e^2/q_e >= (20t)^2 / sum_e q_e ell_e^2
                      = (155/18)t^2.

The ratio to demand energy is 155/72 > 2. The relaxed vector (7,2,5,6,7,2,5,6)t/9 attains equality and satisfies all 31 distinct nontrivial cuts, checked exactly with integer arithmetic. This is a cut relaxation, not a proof that these capacities realize a tensor restriction.

Consequently no single exact restriction on this supply topology can achieve a leading energy coefficient below 2 for balanced equal demands, even with arbitrary local linear maps. The paper allows an ordinary sum of different width profiles and an additive O(1) term; this certificate does not contradict it. The additive constant cannot remove this leading quadratic gap at sufficiently large t.

More generally, if all K summands share the same supply width profile, every cut loses at most log2 K from its demand lower bound, by rank subadditivity. The weighted bound becomes max(0,20t-14 log2 K). If the common energy is at most 8t^2, then

    log2 K >= (20-sqrt(11520/31))*t/14.

This excludes subexponentially many summands with a single common low-energy width profile, not different profiles. It gives a concrete reason to investigate correlated layout-specific maps rather than tune a single materialized channel schedule.

## Reproduction and next gate

    node experiments/finite-crossing.mjs

The exact synthetic evidence is [finite-crossing.json](../results/finite-crossing.json). The previous [native LDE experiment](native-joint-lde.md) is not repeated here. No hardware results are published in this change. The concrete next gate is to find and cost distinct six-party supply profiles together with explicit local maps, preserving the two-term cancellation when contracting real external factors. A rank or wire-width saving is necessary in this approach but not sufficient: local encoding, all selector terms, contraction schedules, decoding, memory and a strong direct comparator must be charged. The two-cut primitive is not a finished six-party compressor or an admitted prover optimization. Neither an upstream HAL nor any cryptographic dependency is modified.
