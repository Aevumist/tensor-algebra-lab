# Compiled public Ziren program structure probe (trial)

## Why this trial exists

The preceding ExtAlu experiments used a reconstructed public `four_ops` test layout and other synthetic inputs. They established exact algebraic identities and standalone C timing, not the rank/selector distribution of compiled recursion verifier programs or full-proof acceleration. The next decision depends on those real structural distributions. This tool obtains them directly from pinned upstream builders and ALU preprocessed trace generators, without executing a private guest, providing a private witness, creating a proving key, or generating a proof.

The upstream revision is [ProjectZKM/Ziren `d991994cb289fa335270f2b8f214132ddc1bc5f8`](https://github.com/ProjectZKM/Ziren/tree/d991994cb289fa335270f2b8f214132ddc1bc5f8). `anchors.txt` contains the Git blob identities checked against this revision. The ALU, univariate skip and binary zerocheck source files were unchanged from the earlier `6dfbec03` study. The pinned source includes the production recursion shape enumerator and the actual program constructors; see `crates/prover/src/shapes.rs`, `crates/prover/src/wrap.rs`, `crates/recursion/circuit/src/machine/programs.rs`, `crates/recursion/core/src/machine.rs`, `crates/recursion/core/src/shape.rs`, and `crates/recursion/core/src/chips/alu_{base,ext}.rs`.

**Status:** the independent C analyzer and Python report checks have executed. The Rust trial binary has been checked against the above public API and source definitions but has **not compiled or executed** here: this environment has no Rust toolchain or upstream dependency network access. The runner is a local qualification trial, not a claim of upstream build success. No actual compiled program histogram, native Apple Silicon measurement, lookup execution, cryptographic transcript or proof result is included. No protocol, verifier, security parameter, dependency or Cargo.lock change is requested. The native Gnark feature is not enabled by the requested build; this is not a claim about the entire backend's cryptographic assumptions.

## Run on an isolated host checkout

From the lab repository root, review the runner and use the upstream-pinned Rust nightly (install that single toolchain explicitly if absent; do not change the default):

```sh
rustup run nightly-2026-09-17 rustc --version
# Only if absent:
# rustup toolchain install nightly-2026-09-17 --profile minimal
bash experiments/ziren-program-profile/run.sh normalize-min compose-1
```

Requirements: existing `git`, `rustup`, host `cc`, Python 3, network access to the public upstream and locked dependencies. No Python package installs. `run.sh` creates/reuses its own pinned detached checkout under `.local-env/ziren-program-profile/ziren`, separate Cargo home and target, and one unique ignored `results/local/ziren-program-profile/run.*` directory per invocation. It refuses source drift or a differing trial file instead of resetting or overwriting work. It checks the actual Git revision and source anchors, adds only an untracked binary entry in the isolated checkout, and invokes `cargo build --locked --release --no-default-features -p zkm-prover --bin tensor_program_profile`. It does not request dev tests, guest toolchain installation, GPU, Go/Gnark native compilation, or any proving run. Compile jobs default to two (`PROFILE_JOBS=1..4`), Rayon is set to four. Actual host compatibility and dependency build remain to be established. Existing toolchain defaults and other project checkouts are not changed. There is no automatic cleanup or remote upload.

The initial two stages are a bounded locating experiment. The optional stages are `normalize-median`, `normalize-max`, `compose-3`, `shrink`, `wrap`. Run larger stages only if the first two complete and the information is needed. The script emits `report.jsonl` (one stage metadata record and both ALU aggregate records per completed stage) and `summary.json`. Only those aggregate files should be shared after local review. Binary preprocessed tables and diagnostic build logs remain local; logs can contain host-specific paths. None of the input files contains a private witness or raw proof. A failure retains the partial local run; it is not silently converted into a success.

### Actual stage selections

- `normalize-min` / `normalize-median` / `normalize-max`: call the upstream `ZKMProofShape::generate_normalize` enumerator, sort its public representatives by input trace cell area, and select the smallest / middle / largest. Preserve the original row order of the selected representative. Call the real `dummy_rows`, `build_normalize_program`, and `fix_shape_kind` with `is_complete=false`. These are **shape representatives**, not an empirical distribution of users' proofs. Ranking by area is not ranking by proof time.
- `compose-1` / `compose-3`: upstream class-0 child rows, the real `ZKMCompressWitnessValues::dummy`, true membership assertions, `build_compose_program`, and `fix_shape_kind("compose")`. Arity 3 is the pinned reduce batch size. Non-root only; no fake proof verification.
- `shrink`: the actual root-class child shape and `build_wrap_program` (despite its name it emits the inner-config shrink program), exact frozen shrink caps transcribed from the pinned `ZKMProver::shrink_shape`, and the same cap checks.
- `wrap`: explicitly follows the pinned outer `wrap_program` builder (`WrapConfig`, `verify_wrap_jagged`, `ReduceToRoot`, fixed power-of-two output rows) for a dummy shrink shape. It does not invoke a SNARK wrapper. This is a separate optional stage, not the same as `shrink`.

The metadata describes the actual compiled program's `setup_digest`, instruction count, organic per-chip row heights, pinned row counts and widths. Organic counts come from the upstream instruction-based height calculation, not a measured execution record. The digest binds the public program and shape, not proof acceptance. `build_ms` includes the stage's dummy/shape setup and compiler work; it is not proof generation or a comparable isolated kernel metric. No `ZKMProver::new()` prewarming, key or VK-map initialization is needed for this probe. The C analyzer receives actual `generate_preprocessed_trace` results from the source-typed BaseAlu/ExtAlu column structs, not reconstructed address sequences.

## Exact analysis and boundaries

`ZPREP001` is a local binary interchange, never a proof format: 8-byte magic, little-endian u32 inner width (1/5), u32 prep width (40), u64 row count, u64 ALU instruction count; then 40 canonical u32 field words per row. Each of four entries contains out/in1/in2 addresses, add/sub/mul/div flags, div-active, div-soundness, multiplicity. Typed column extraction avoids assuming raw Rust layout or serializing Montgomery representations. The independent analyzer rejects invalid header/field encoding, non-one-hot live flags, inconsistent division gates, nonzero padding, wrong instruction count and trailing bytes. A final incomplete 16-row block is analytically padded with zero rows without changing the reported committed height.

- Exact global column rank of the actual 40-column prep matrix over KoalaBear and of the 20 derived selector forms (real/add/sub/mul/div for each entry). Streaming elimination stores at most 40 pivot rows. `selector_rank <= prep_rank`. Counts are independent of the representation used to generate the matrix.
- Per 16-row block: count zero, nonzero constant, nonconstant selector forms; count distinct nonconstant 16-node patterns by exact finite base-2/base-3 encoding (no hashing collisions). This identifies which gates can be removed, have reduced degree, or require variable-degree handling. A constant nonzero division gate can be 2, not only 1.
- For the 12 main vector columns, exact candidate relations from identical public address-and-padding signatures, all-padding zeros, and uniform add/sub residuals. Compute relation rank and its annihilator dimension, both for the earlier optimistic address candidate and a conservative one that refuses to identify zero-multiplicity output occurrences with other addresses. The period histogram counts first independent signature representatives, not optimal basis choice. These are **candidate** relations: runtime/executor equality and all omitted private coordinates still need validation, and lookup verification cannot be omitted. Address zero is distinguished from padding. A dead output cannot be assumed bound just because its public address repeats. The analyzer does not test actual private values or claim every arbitrary witness satisfies these candidate relations.
- Count pairs whose first binary join needs a strictly larger space than either child: the parent relation space is the intersection of child relation spaces. For relation matrices A,B, `dim(V_A+V_B)=12-rank(A)-rank(B)+rank([A;B])`. This is an exact dimension of the declared candidate spaces, not a predicted proof-time reduction. No higher-level basis tree is materialized by this probe.

`summary.json` cross-checks stage and ALU shapes, counts, histograms, ranks and program digest, and reports static trace-cell shares and mean candidate dimensions. These are structural triage signals, **not phase timings or an Amdahl estimate**. A high-rank real table or sparse occurrence of useful relations is a reason not to integrate a speculative candidate globally. A low-rank table is only a reason to pursue native matched proof qualification with unchanged commitments, transcript and independent verification. Other chips' exact ranks and their runtime costs remain unmeasured.

## Executed analyzer verification

```sh
cc -O3 -std=c11 -Wall -Wextra -Werror profile.c -o /tmp/zprep-profile
python3 selftest.py /tmp/zprep-profile
cc -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer profile.c -o /tmp/zprep-san
python3 selftest.py /tmp/zprep-san
```

The independent Python modular matrix-elimination oracle checks 50 accepted fixtures (including both ALUs, the reconstructed public four-op layout, disjoint, alternating and zero-multiplicity addresses, exact padding and empty tables), and 13 rejected malformed input files. It compares the entire aggregate record, not only ranks. The summary validator also accepts one valid synthetic triple and rejects seven corrupted/incomplete reports. The release C and ASan/UBSan outputs match byte-for-byte; see `selftest.json`. These tests qualify the analyzer, not the uncompiled Rust entry, actual program layouts or proof performance. No user hardware data is stored here.
