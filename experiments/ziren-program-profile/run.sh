#!/usr/bin/env bash
# Standalone public-only trial. Temporarily repairs one reviewed upstream
# lockfile omission in its isolated checkout; never changes dependency versions.
set -euo pipefail
umask 077
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
root=$(cd "$here/../.." && pwd -P)
revision=d991994cb289fa335270f2b8f214132ddc1bc5f8
origin=https://github.com/ProjectZKM/Ziren.git
nightly=nightly-2026-09-17
lock_before=75696a43b4ba84f015f102fbbc69dfa9293ca7e3
lock_after=89d9e310f241f7c3bb93ba96ba93e797e146da60
lock_patch="$here/cargo-lock-zkm-cuda.patch"
fail() { printf '%s\n' "$*" >&2; exit 1; }
export RUSTUP_HOME="${RUSTUP_HOME:-$HOME/.rustup}"
export PATH="$HOME/.cargo/bin:$PATH"
command -v rustup >/dev/null || fail 'rustup is required (existing installation is sufficient).'
command -v cc >/dev/null || fail 'A host C compiler is required.'
command -v python3 >/dev/null || fail 'Python 3 is required for independent aggregate validation.'
if ! rustup run "$nightly" rustc --version >/dev/null 2>&1; then
    fail "Pinned nightly is absent. Install explicitly: rustup toolchain install $nightly --profile minimal"
fi
if [ "$#" -eq 0 ]; then set -- normalize-min compose-1; fi
seen=' '
for stage in "$@"; do
    case "$stage" in normalize-min|normalize-median|normalize-max|compose-1|compose-3|shrink|wrap) ;; *) fail "Unknown stage: $stage" ;; esac
    case "$seen" in *" $stage "*) fail "Duplicate stage: $stage" ;; esac
    seen="$seen$stage "
done
work="$root/.local-env/ziren-program-profile"
checkout="$work/ziren"
mkdir -p "$work" "$root/results/local/ziren-program-profile"
# No shared Mac project checkout; reuse this isolated source only at the exact pin.
if [ ! -e "$checkout" ]; then
    mkdir "$checkout"
    git -C "$checkout" init -q
    git -C "$checkout" remote add origin "$origin"
fi
[ ! -L "$checkout" ] && [ -d "$checkout/.git" ] || fail 'Expected an isolated non-symlink Git checkout.'
[ "$(git -C "$checkout" remote get-url origin)" = "$origin" ] || fail 'Unexpected upstream origin.'
if ! git -C "$checkout" rev-parse --verify HEAD >/dev/null 2>&1; then
    [ -z "$(git -C "$checkout" status --porcelain)" ] || fail 'Nonempty uninitialized checkout.'
    git -C "$checkout" fetch --depth=1 --no-tags origin "$revision"
    [ "$(git -C "$checkout" rev-parse FETCH_HEAD)" = "$revision" ] || fail 'Unexpected fetched revision.'
    git -C "$checkout" checkout --detach "$revision"
fi
[ "$(git -C "$checkout" rev-parse HEAD)" = "$revision" ] || fail 'Checkout drift: no automatic reset.'
[ -z "$(git -C "$checkout" status --porcelain --untracked-files=no)" ] || fail 'Tracked upstream files are modified.'
while read -r sha path; do
    [ "$(git -C "$checkout" rev-parse "HEAD:$path")" = "$sha" ] || fail "Source anchor mismatch: $path"
done < "$here/anchors.txt"
# Put the new trial in the circuit crate. The older, untracked prover trial
# (if present) is retained but is never built. No FFI stubs or source patches.
trial_dir="$checkout/crates/recursion/circuit/src/bin/tensor_program_profile"
trial="$trial_dir/main.rs"
[ -z "$(git -C "$checkout" ls-files -- crates/recursion/circuit/src/bin/tensor_program_profile/)" ] || fail 'Trial path is tracked.'
mkdir -p "$trial_dir"
[ ! -L "$trial_dir" ] && [ ! -L "$trial" ] || fail 'Unexpected symlink at trial path.'
if [ -e "$trial" ]; then
    cmp -s "$here/tensor_program_profile.rs" "$trial" || fail 'Existing trial differs; retain it and investigate.'
else
    cp "$here/tensor_program_profile.rs" "$trial"
fi
python3 "$here/extract_normalize.py" "$checkout/crates/prover/src/shapes.rs" "$trial_dir/normalize_shapes.rs"
export CARGO_HOME="$work/cargo"
export CARGO_TARGET_DIR="$work/target"
export CARGO_NET_GIT_FETCH_WITH_CLI=true
export RAYON_NUM_THREADS=4
unset RUSTUP_TOOLCHAIN RUSTFLAGS CARGO_ENCODED_RUSTFLAGS CARGO_BUILD_TARGET
jobs=${PROFILE_JOBS:-2}
case "$jobs" in 1|2|3|4) ;; *) fail 'PROFILE_JOBS must be 1..4.' ;; esac
run=$(mktemp -d "$root/results/local/ziren-program-profile/run.XXXXXX")
printf 'Local run directory: %s\n' "$run"
lock_patched=0
restore_lock() {
    [ "$lock_patched" -eq 1 ] || return 0
    if [ "$(git -C "$checkout" rev-parse HEAD)" != "$revision" ] ||
       [ "$(git -C "$checkout" hash-object Cargo.lock)" != "$lock_after" ] ||
       ! git -C "$checkout" diff --cached --quiet -- Cargo.lock; then
        printf 'Unexpected lockfile/checkout change; refusing to overwrite it.\n' >&2
        return 1
    fi
    git -C "$checkout" apply --reverse --check "$lock_patch" || return 1
    git -C "$checkout" apply --reverse "$lock_patch" || return 1
    [ "$(git -C "$checkout" hash-object Cargo.lock)" = "$lock_before" ] || return 1
    lock_patched=0
    printf 'Restored the pinned upstream lockfile.\n'
}
finish() {
    status=$?
    trap - EXIT
    restore_lock || status=1
    if [ "$status" -ne 0 ]; then printf 'Stopped; retained local run directory: %s\n' "$run" >&2; fi
    exit "$status"
}
trap finish EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
cc -O3 -std=c11 -Wall -Wextra -Werror "$here/profile.c" -o "$run/profile"
python3 "$here/selftest.py" "$run/profile" > "$run/analyzer-selftest.json"
# The pinned workspace lock omits three already-declared zkm-cuda dev
# dependency edges. Apply exactly the reviewed offline resolver diff, not
# cargo update. No dependency package, version, source or checksum changes.
[ -z "$(git -C "$checkout" status --porcelain --untracked-files=no)" ] || fail 'Tracked upstream files are modified before build.'
[ "$(git -C "$checkout" hash-object Cargo.lock)" = "$lock_before" ] || fail 'Unexpected original lockfile hash.'
git -C "$checkout" apply --check "$lock_patch"
git -C "$checkout" apply "$lock_patch"
lock_patched=1
[ "$(git -C "$checkout" hash-object Cargo.lock)" = "$lock_after" ] || fail 'Unexpected repaired lockfile hash.'
[ "$(git -C "$checkout" status --porcelain --untracked-files=no)" = ' M Cargo.lock' ] || fail 'Unexpected tracked changes before build.'
printf 'Lockfile: %s -> %s (three dependency edges only)\n' "$lock_before" "$lock_after" | tee "$run/lock-repair.log"
# Check the selected host dependency graph before compiling. The original
# prover imports Gnark even with native disabled; the circuit crate does not
# need the prover or its FFI for this analysis-only binary.
(cd "$checkout" && rustup run "$nightly" cargo tree --locked --no-default-features -p zkm-recursion-circuit --edges normal,build --prefix none --format '{p}') > "$run/dependency-tree.txt"
if grep -Eq '(^|[[:space:]])(zkm-prover|zkm-recursion-gnark-ffi|zkm-cuda|test-artifacts)([[:space:]]|$)' "$run/dependency-tree.txt"; then
    fail 'Unexpected prover, Gnark, CUDA or guest-test dependency in the circuit-only graph.'
fi
# No tests, guest build, CUDA, native Gnark, key setup or proof generation
# are requested. Keep --locked even with the exact local correction.
(cd "$checkout" && rustup run "$nightly" cargo build --locked --release --no-default-features -p zkm-recursion-circuit --bin tensor_program_profile -j "$jobs") 2>&1 | tee "$run/build.log"
restore_lock || fail 'Could not restore the original lockfile safely.'
[ -z "$(git -C "$checkout" status --porcelain --untracked-files=no)" ] || fail 'Build modified tracked upstream files.'
exe="$CARGO_TARGET_DIR/release/tensor_program_profile"
[ -x "$exe" ] || fail 'Expected host binary not found.'
for stage in "$@"; do
    printf 'Compiling public program: %s\n' "$stage"
    out="$run/$stage"; mkdir "$out"
    "$exe" "$stage" "$out" 2>&1 | tee "$out/compile.log"
    # Produce a complete triple before appending any part of it to the report.
    "$run/profile" "$out/BaseAlu.prep.bin" "$stage" > "$out/base.json"
    "$run/profile" "$out/ExtAlu.prep.bin" "$stage" > "$out/ext.json"
    cat "$out/program.json" "$out/base.json" "$out/ext.json" > "$out/report.jsonl"
    python3 "$here/summarize.py" "$out/report.jsonl" > "$out/summary.json"
    cat "$out/report.jsonl" >> "$run/report.jsonl"
done
python3 "$here/summarize.py" "$run/report.jsonl" > "$run/summary.json"
[ -z "$(git -C "$checkout" status --porcelain --untracked-files=no)" ] || fail 'Trial modified tracked upstream files.'
printf '\nAggregate files (review locally before sharing):\n%s\n%s\n' "$run/report.jsonl" "$run/summary.json"
cat "$run/summary.json"
