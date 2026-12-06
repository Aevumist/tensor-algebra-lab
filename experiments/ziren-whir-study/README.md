# Native WHIR marginal contraction qualification (pending execution)

The purpose of this bundle is to carry the independently published [WHIR first-batch marginal contraction](https://github.com/Aevumist/finite-fourier-lab/tree/56e2bdce/experiments/whir-marginal) into the actual pinned Ziren CPU prover. It does not repeat that C experiment, claim a paper-derived strict saving, or apply any cryptographic protocol change. All arithmetic in this first Rust trial uses the original generic field operations; the C experiment's wide-integer reductions and synthetic support pruning are deliberately not ported here.

## Source contract and candidates

Pin: Ziren `d991994cb289fa335270f2b8f214132ddc1bc5f8`, Plonky3 `5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091`. The earlier native grind study is reused as an exact overlay. Every timed configuration uses its ordered-packed LogUp grinder; the upstream WHIR grinding path is unchanged. The unmodified CPU prover and verifier remain the independent oracle.

The native `whir/sumcheck.rs::eq_table` independently multiplies all n factors for every index, i.e. n*2^n extension products. The existing `whir/stacked.rs` builds the full initial table twice. For an LSB-first point, expanding each prefix weight a into (a-a*z, a*z), with the first result at its original index and the second at index+length, costs 2^n-1 extension products and the same number of subtractions. No division or invertibility assumption. The tree variant parallelizes large levels. The reuse variant retains the initial table from stripe evaluation and moves it into the ordinary folder.

The marginal route additionally removes the full-size initial equality table and virtual polynomial. For first-batch width B=2^ff and index B*u+v, use low and high equality factors l[v], h[u]. Compute per-stripe M[s,v]=sum_u h[u]*f_s[B*u+v] and original stripe evaluations sum_v l[v]*M[s,v]. Observe those values in the original order, including zeros. After original batching grinding and lambda, combine the marginals to q[v]=sum_s lambda^s*M[s,v]. Apply the unchanged transcript-bearing `WhirFolder::fold_variables` to q and l. By bilinearity every polynomial coefficient agrees with the full first batch; after the sampled challenges r, directly materialize the folded polynomial sum_(s,v) lambda^s*eq(r)[v]*f_s[B*u+v] and folded weight h[u]*l_folded. Later encoding, commitments, openings and folds are unchanged. Original immutable stripes remain available to the normal opening consumer. Do not advance a challenge or assume a secret witness is zero. No support pruning.

The marginal route only runs without a device engine and with zero starting OOD samples, exact stripe lengths and supported first-batch width (1..6 bits). Otherwise the original folder path is available. The runner requires the actual targeted path to execute; a fallback is not a positive result. The source markers and original Git blobs are checked before any edits. The accepted grind overlay and the original public proof fixture are reused without changing their committed bytes. The source trial introduces no new dependency or unsafe block.

## Run

```sh
python3 experiments/ziren-whir-study/run.py
```

Defaults: existing isolated source/cache, dynamic geometry, four global Rayon workers, two build jobs, two public workloads, three rotated independent process samples for each of five modes:
- reference: original WHIR arithmetic (already optimized LogUp);
- tree: prefix product construction;
- reuse: tree plus reuse of initial table;
- marginal: tree plus exact first-batch contraction;
- reference-aa: identical reference path under a separate label.

The plain binary is compiled without source overlays. A shadow run compares the original stripe evaluations, real first-batch sumcheck coefficients, PoW witnesses, challenges, claim, and every folded polynomial and weight cell against the dense folder at the same challenger state. It is excluded from performance sampling. All proofs must match the plain proof byte-for-byte, pass a separate invocation of the plain verifier with its original VK, and reject both existing tamper cases. Reports retain complete raw samples, paired proof and WHIR ratios, same-source variation, actual stripe geometry and upstream phase logs, and peak process RSS. Overlapping timing scopes are not additive. The runner restores tracked source and exact lock bytes before proof execution and on ordinary build failure; unexpected edits are retained, and a hard interruption can leave the overlay. Do not concurrently run the other lab scripts.

The complete reports, executable binaries, proof files, verification keys and local host diagnostics are kept under ignored local results. Review compact stdout before sharing. The selected public dynamic workloads are bounded validity fixtures, not production Normalize/Compose proofs or the fixed class0/production root geometry; those require separate native qualification. The existing fixed 21-bit stacking height, query counts and grinding bits are preserved.

## Validation status

The additional seven stacked-source markers and one sumcheck-source marker were checked for unique occurrence at the pinned source. The independent C derivation and results are retained in the linked public Fourier experiment. This new Rust overlay and Python orchestration have not yet been compiled or executed on a native Rust host; no new proof, runtime or memory claim is made. No private run data is included. Use the native tree/reuse path as a stronger comparator before attributing any gain to marginal contraction. If it fails to improve full proof latency beyond same-source variation, keep the simpler winning path and do not retune the same rejected model.
