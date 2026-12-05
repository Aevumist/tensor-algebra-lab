# Exact energy shells, a routing obstruction, and closed crossing contractions

## Source and scope

This continuation builds on [finite crossing](finite-crossing.md) and the November 24 [OpenAI geometry preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/curvature.tex). Relevant recent work:

- Sebastian Pokutta, [Exact-energy crossing decompositions and balanced fusion](https://lemmata.iol.berlin/energy-shell-crossings/), 2026-11-27. Theorem 1 removes the separate mode index by choosing exact energy shells, with integral dual normalization; Theorem 2 composes crossings along a balanced tree, retaining distinct transversal cuts.
- Kirill Khoruzhii, [Crossing Decomposition for Subquadratic Noncommutative Circuits](https://lemmata.iol.berlin/crossing-decomposition), 2026-11-02, updated 2026-11-27. Connects crossing decompositions to noncommutative circuits and rectangular matrix multiplication.
- Edgar Solomonik and Markus Blaeser, [Simultaneous Matrix Multiplication by Tensor Contraction Aggregation](https://arxiv.org/abs/2610.26563), 2026-10-19. Explicit aggregation and symmetric contraction identities; the current construction below is an independent application of the already checked swap identity, not a reproduction of their general algorithm.

Indexed theorem/proof excerpts were inspected; direct full-text retrieval of these three new manuscripts was incomplete. We do not assert independent verification of their Lean developments, integral dual families, or full algorithms. The experiments are synthetic and use only exact field arithmetic. No new curve, pairing, RSA, discrete-logarithm, lattice assumption, trusted setup, cryptographic primitive or proof-security parameter is introduced.

## 1. Exact shell: eliminate mode as an independent index

Use doubled energy H2,E2 and the normal-product coefficient formula from the prior experiment. Restrict I,J to exactly H2, and alpha,beta to exactly E2. For fixed intermediate state gamma of doubled energy G and shift s, the multiplier index is forced:

    l_plus = (E2 + H2 + 2s - G)/2
    l_minus = (G - E2 + H2 + 2s)/2.

Require integer l in [0,H2-1]. This merges the mode and state indices before forming the factors. All labels in a shell have the same cardinality parity, so the reversed-product sign is fixed even when cardinality differs. The coefficient target is the signed Pascal-minor Gram pairing for equal cardinalities and zero otherwise. We check that pairing and invert it modulo BabyBear, separately for each selected shell. This is a field-specific independent adaptation, not the new paper's division-free integral normalization. A singular pairing would reject the instance; no characteristic-two claim follows.

The explicit factors are summed and reconstructed before and after Gram normalization. Small cases use a separate multiplier-mode loop as an oracle. The result distinguishes the loose allocated mode-times-state budget, states assigned a mode, live nonzero outer products, and actual flattening rank after elimination. Eliminating the independent mode coordinate does not promise savings relative to a schedule that already prunes forbidden modes.

| H2 | E2 | s | X dimension | Y dimension | direct cut rank | plus live/rank | minus live/rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 8 | 0 | 2 | 2 | 4 | 17/4 | 13/4 |
| 12 | 12 | 0 | 3 | 3 | 9 | 39/9 | 31/8 |
| 16 | 16 | 0 | 5 | 5 | 25 | 117/25 | 95/25 |
| 20 | 20 | 0 | 7 | 7 | 49 | 259/49 | 214/49 |
| 24 | 24 | 0 | 11 | 11 | 121 | 533/121 | 447/121 |
| 16 | 12 | -1 | 5 | 3 | 15 | 60/15 | 76/15 |
| 12 | 16 | 1 | 3 | 5 | 15 | 87/15 | 47/15 |

Executed 7 profiles, 18214 integral coefficient checks against the Gram target, 18214 normalized identity checks, and 2344 separately scheduled mode-merging comparisons. The tested shell ranks do not give a simultaneous strict reduction. A partition DP using distinct odd parts gives the first equal positive even doubled shell with Q(2H2) < p(H2)^2 at H2=104, dimension 3223, state bound 10284398. This is an analytic state-count certificate, not an executed factor map. The recurrence for balanced fusion is recorded with the number of cuts and total rank slots, not just per-cut rank. For base dimension 16, the first two bounds are 1,996 and 5,083,730, above the corresponding direct ranks 256 and 65,536. We do not port those enormous explicit state schedules.

## 2. Different layouts alone do not suffice for two-center routing

Use the six-party supply graph and masses from [the previous certificate](finite-crossing.md#3-why-one-fixed-width-profile-cannot-implement-the-six-party-saving). Consider a narrower constructive model: each term has two unsplit local factors across the aligned cut AC|BD (or the reflected crossed cut BC|AD). Place the factors at any supply vertices U,V, route the four external indices of width t to their respective factor sites and route an internal factor rank index of width r between U,V. Paths may be split fractionally; average width profiles may mix placements. There are no additional algebraic decompositions of the local factors.

Give the edges AC, AM, CM, DN, BC, BN, CN, DM integer prices (60,35,25,25,55,45,24,24). By shortest-path lower bounds, for r >= 7t/5 every placement costs at least t times

    d(A,U)+d(C,U)+d(B,V)+d(D,V)+(7/5)d(U,V).

The minimum of the 36 possible placements is exactly 818/5, verified by integer Floyd-Warshall and exhaustive enumeration. The reflected orientation uses the reflected prices and masses. Cauchy-Schwarz then bounds the supply energy divided by demand energy 4t^2 below by 62228532/30368800 = 2.049094202 > 2. The same bound holds for convex averages of the declared routings. Even the ideal symmetric asymptotic crossing width sqrt(2)t is above 7t/5. Thus merely installing that balanced factorization at two supply sites and transporting its labels cannot supply the strict leading energy saving. This does not bound the paper's different-profile general local maps, other crossing decompositions, or arbitrary tensor networks. Asymmetric small-width terms are not excluded individually. We need to change local contractions, not just edge allocation.

## 3. Execute the entire contracted consumer

Take four independent families of n matrices of side m over BabyBear:

    S = sum_{i,j} tr(A_i B_j C_i D_j).

This is the scalar contraction of a K4 tensor network: opposite edges have dimension n, cyclic edges have dimension m. It is not the identity map and does not require a materialized four-index output. Apply T=(T+R)-R from the previous experiment. The first term gives 2 times each diagonal trace and, for each i<j,

    tr((A_i B_j + A_j B_i)(C_i D_j + C_j D_i)).

The correction uses cyclicity of trace:

    tr((sum_i D_i A_i)(sum_j B_j C_j)).

For each mixed sum, compute (A_i+A_j)(B_i+B_j) and subtract the two cached diagonal products. Do the same for C,D. This evaluates the closed contraction without reconstructing the independent product arrays or the four-leg tensor. The aligned baseline uses 2n^2 matrix multiplications and n^2 trace products; this route uses n^2+3n matrix multiplications and n(n+1)/2+1 trace products, with all input additions, corrections, diagonal weighting, final trace sums and all nested matrix-kernel field arithmetic charged.

A fair control must include the third, opposite-pair cut, which contracts A,C over i and B,D over j into two m^2-by-m^2 intermediates. It can dominate for large n relative to m. Both cyclic adjacent cuts are checked; they have equal arithmetic counts. Square kernels include direct and Strassen with leaves 2,4,8 or the whole side, as applicable. The opposite cut is executed with a largest dividing power-of-two tile at the smaller sizes; at larger shapes its explicit recurrence is evaluated analytically rather than allocated. This is a strong declared comparison set, not an optimal general tensor-contraction algorithm. Field operations have equal unit costs; data movement, allocation, dispatch, index arithmetic, compiler lowering and peak RSS are not measured. The candidate caches 2n matrices (2nm^2 field words) of diagonal products, plus temporary matrices and matrix-kernel workspaces. The adjacent direct control need not keep this cache. The opposite cut has 2m^4 field words of intermediate outputs. The full ledger includes all correction arithmetic but not these memory costs as field operations.

| n | m | best direct route | direct logical ops | crossing logical ops | saving |
|---:|---:|---|---:|---:|---:|
| 2 | 2 | adjacent | 127 | 193 | -51.97% |
| 3 | 2 | opposite | 191 | 386 | -102.09% |
| 4 | 4 | adjacent | 4095 | 4355 | -6.35% |
| 6 | 8 | adjacent | 73727 | 62981 | 14.58% |
| 8 | 8 | adjacent | 131071 | 104455 | 20.31% |
| 12 | 8 | opposite | 196607 | 218123 | -10.94% |
| 16 | 8 | opposite | 260095 | 372751 | -43.31% |
| 8 | 16 | adjacent | 1040383 | 772615 | 25.74% |
| 16 | 16 | adjacent | 4161535 | 2716687 | 34.72% |

Executed 4096 exhaustive basis assignments on the independent six-index oracle, 19 direct dense/boundary cases and 9 complete shape comparisons. All adjacent and crossing candidates actually execute, including the largest rows; large opposite controls are clearly marked analytic in the JSON. At n=m=16 the candidate beats the best declared control by 34.72% in total logical arithmetic, not just rank or number of matrix calls. At n=12,16 with m=8 the opposite direct cut defeats it. No global speedup or universal superiority is asserted.

## 4. Proof-side relevance and decision

The scalar K4 contraction is a meaningful finite consumer for a crossing identity and a possible graph-structured polynomial sumcheck workload. Each Boolean edge bit would occur in exactly two multilinear factors, so a round polynomial has degree at most two. A useful next test is the full exact sumcheck message schedule with unequal remaining edge dimensions, all evaluations, restrictions and a shape-aware best direct contraction control. It would still be an interactive synthetic arithmetic experiment, not a zero-knowledge proof or cryptographic proof-system integration.

The public synthetic STARK HAL at the previously pinned baseline primarily uses LDE, hashing, polynomial mixing, point evaluation and FRI; there is no verified K4 contraction in that profile. The recent public Fourier [check-split reuse checkpoint](https://github.com/Aevumist/finite-fourier-lab/blob/c5fd35c7a9daed5d0cd98beeea6cbcf74219e929cb8427ec91234e83b19bdbe0/CHECKPOINT.md) is relevant to LDE, not evidence for this K4 route. Do not use a new protocol, altered proof statement or new assumption just to manufacture a matching workload. Standalone C/Rust timing and an actual proof workload are separate gates. No private data or native performance result is published, and no Rust runtime or dependency changes are made.

## Reproduce

    node experiments/exact-shell-crossing.mjs
    node experiments/closed-crossing-contraction.mjs

[Exact shell ledger](../results/exact-shell-crossing.json) and [closed contraction ledger](../results/closed-crossing-contraction.json).
