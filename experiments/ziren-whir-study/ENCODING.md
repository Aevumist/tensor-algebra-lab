# Native folded-codeword encoding qualification (pending execution)

This trial isolates the actual remaining interleaved Reed–Solomon encoding of the host WHIR path. It reuses the existing native proof fixture and the ordered-packed LogUp, marginal WHIR, and first-post-commit STIR row overlays. No historical timing or private run data is included.

## Source and mathematical contract

Pinned upstream Ziren: `d991994cb289fa335270f2b8f214132ddc1bc5f8`; Plonky3: `5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091`. The pinned `config.rs` dispatches trace commitments through `whir::jagged::commit_jagged_whir_from_stripes`, which calls `StackedWhirProver::commit_stripes`. In `whir/stacked.rs` the post-fold host branch pads the extension-field vector by the configured rate, transforms the interleaved coefficient matrix with an extension-field DFT, then flattens its basis coefficients before the ordinary Merkle commitment. Both initial trace commitments are timed separately but not optimized in this study.

For a degree-five extension E/F, when the exact DFT generator g in E equals the embedded generator of F, the DFT is F-linear coordinate by coordinate. The base-field input matrix has columns in the order (interleaved residue, extension basis coordinate); its natural-row-order DFT gives exactly the same matrix as the original extension transform followed by flattening. This avoids generic extension-field twiddle arithmetic without changing any element of the output. The root and power-of-two geometry are checked at runtime; unsupported plane geometry falls back to the reference path and cannot count as a successful candidate in the runner.

The zero-tail DFT control invokes the pinned dependency's existing `dft_batch_padded` implementation. Its input has the full final matrix height with an explicitly initialized zero tail of precisely the configured rate. No witness-dependent zero detection. The shadow mode compares every output cell of all three alternatives, not only a digest, against the original full extension DFT. The original MMCS receives the unchanged row-major codeword and commits and opens as before.

The two optimizations are classical exact algebra and reuse of an already available dependency primitive, not the finite Fourier paper's strict saving recursion or a new tensor exponent result. This is the baseline to beat before trying a more elaborate encoding algorithm.

## Execute

```sh
python3 experiments/ziren-whir-study/run.py --study encoding
```

The default uses the same isolated checkout, lock correction, nightly, and Cargo cache, two public dynamic workloads, four global Rayon workers, two build jobs, and three rotated independent process samples per mode. Existing `whir` and `stir` study modes remain available. No need to repeat them.

- reference: original extension-field DFT and flattening.
- padded: extension-field zero-tail DFT and flattening.
- planes: base-field coordinate matrix DFT.
- planes-padded: coordinate matrix plus the zero-tail DFT.
- reference-aa: identical reference path under a separate label.

The timed modes hold the previously qualified arithmetic overlays fixed. For both post-fold committing rounds, record exact codeword dimensions, rate, live input length, encoding time (including allocations, padding and conversion), and Merkle commitment time separately. Time the initial encoding/Merkle commits for attribution only; all modes retain the original initial-stripe algorithm. Report paired encoding and full-proof times, A/A variation, and peak process RSS. The plain build provides the unmodified proof oracle; all trials require identical complete proof bytes and independent plain verification using the same baseline VK, including both existing rejection tests. The shadow compares the entire matrices, then completes an ordinary proof through the unchanged MMCS and opening path; it is excluded from performance comparisons.

## Validation and limitations

Both additional source insertion markers were checked for unique occurrence in the pinned stacked source. The prior STIR overlay does not modify those markers. The actual initial commitment dispatch and pinned DFT interface/implementation were inspected. The updated runner additionally checks the source blobs for the commitment dispatch and the actual Plonky3 padded DFT implementation. Native compilation, full matrix comparisons, proof verification, timings and memory results for this encoding overlay are still **pending**. This trial covers the two bounded dynamic public workloads and their core WHIR schedule, not large Normalize/Compose or high-expansion root proofs. No protocol/security changes, new dependencies, unsafe code, or owner-specific data. Review the local report before sharing; all raw data and artifacts remain in ignored local results. Do not execute concurrent experiments in the same checkout.
