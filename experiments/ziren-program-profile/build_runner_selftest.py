#!/usr/bin/env python3
"""Test build orchestration with a synthetic Git fixture, not a Rust build."""
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("extract_normalize", HERE / "extract_normalize.py")
extract = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extract)

# Deliberately tiny source with all extraction markers. It is never offered
# as a real recursion program or executed as Rust.
SOURCE = '''pub type CoreMachine = zkm_pcs::StarkMachine<F, A>;

/// Which prover sets a program's key up:
impl ZKMProofShape {
    pub fn generate_normalize(machine: &CoreMachine) -> Vec<Self> {
        let mut out = Vec::new();
        out.push(Self::Normalize(OrderedShape { inner: rows }));
        out
    }

    /// The class of a real core shard at `rows`
}
'''


def run(*args, cwd=None, env=None):
    return subprocess.run(args, cwd=cwd, env=env, check=True, capture_output=True, text=True).stdout


def refuse(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("unexpected acceptance")


def check_extractor(directory):
    adapted = extract.adapt(SOURCE).encode()
    assert b"-> Vec<OrderedShape>" in adapted
    assert b"out.push(OrderedShape { inner: rows });" in adapted
    for text in (SOURCE + SOURCE,
                 SOURCE.replace("pub type CoreMachine", "pub type Other"),
                 SOURCE.replace("out.push(Self::Normalize", "out.push(Self::Other"),
                 SOURCE.replace("    /// The class of a real core shard at `rows`", "    /// Wrong end marker")):
        refuse(lambda: extract.adapt(text))
    dst = directory / "generated.rs"
    extract.install_exact(dst, adapted)
    extract.install_exact(dst, adapted)
    refuse(lambda: extract.install_exact(dst, b"different"))
    assert dst.read_bytes() == adapted
    link = directory / "link.rs"
    link.symlink_to(dst)
    refuse(lambda: extract.install_exact(link, adapted))
    src = directory / "shapes.rs"
    src.write_text(SOURCE)
    result = subprocess.run(["python3", str(HERE / "extract_normalize.py"), str(src), str(directory / "reject.rs")], capture_output=True, text=True)
    assert result.returncode != 0 and not (directory / "reject.rs").exists()
    return adapted


def check_runner(directory, generated):
    # The test edits only an ephemeral copy of the runner's pin constants.
    # A fake rustup reports a dependency graph and then refuses to compile.
    # This cannot establish that a real Rust target compiles or runs.
    lab = directory / "lab"
    trial = lab / "experiments/ziren-program-profile"
    trial.mkdir(parents=True)
    for name in ("profile.c", "selftest.py", "summarize.py", "tensor_program_profile.rs"):
        shutil.copyfile(HERE / name, trial / name)
    upstream = lab / ".local-env/ziren-program-profile/ziren"
    source = upstream / "crates/prover/src/shapes.rs"
    source.parent.mkdir(parents=True)
    source.write_text(SOURCE)
    lock = upstream / "Cargo.lock"
    lock.write_text('version = 4\n\n[[package]]\nname = "zkm-cuda"\nversion = "2.1.0"\ndependencies = [\n "zkm-core-machine",\n "zkm-prover",\n]\n')
    original = lock.read_bytes()
    run("git", "init", "-q", cwd=upstream)
    run("git", "remote", "add", "origin", "https://github.com/ProjectZKM/Ziren.git", cwd=upstream)
    run("git", "add", ".", cwd=upstream)
    run("git", "-c", "commit.gpgsign=false", "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid", "commit", "-qm", "Synthetic runner fixture", cwd=upstream)
    revision = run("git", "rev-parse", "HEAD", cwd=upstream).strip()
    repaired = original.replace(b' "zkm-prover",\n', b' "test-artifacts",\n "zkm-pcs",\n "zkm-primitives",\n "zkm-prover",\n')
    lock.write_bytes(repaired)
    (trial / "cargo-lock-zkm-cuda.patch").write_text(run("git", "diff", "--", "Cargo.lock", cwd=upstream))
    lock.write_bytes(original)
    (trial / "anchors.txt").write_text(f"{extract.blob_id(original)} Cargo.lock\n{extract.blob_id(SOURCE.encode())} crates/prover/src/shapes.rs\n")
    text = (HERE / "extract_normalize.py").read_text().replace(extract.SOURCE_BLOB, extract.blob_id(SOURCE.encode())).replace(extract.GENERATED_BLOB, extract.blob_id(generated))
    (trial / "extract_normalize.py").write_text(text)
    text = (HERE / "run.sh").read_text().replace("revision=d991994cb289fa335270f2b8f214132ddc1bc5f8", "revision=" + revision).replace("lock_before=75696a43b4ba84f015f102fbbc69dfa9293ca7e3", "lock_before=" + extract.blob_id(original)).replace("lock_after=89d9e310f241f7c3bb93ba96ba93e797e146da60", "lock_after=" + extract.blob_id(repaired))
    (trial / "run.sh").write_text(text)
    old_trial = upstream / "crates/prover/src/bin/tensor_program_profile.rs"
    old_trial.parent.mkdir(parents=True)
    old_trial.write_text("prior untracked trial\n")
    home = directory / "home"
    rustup = home / ".cargo/bin/rustup"
    rustup.parent.mkdir(parents=True)
    rustup.write_text('''#!/usr/bin/env bash
set -eu
case "$3" in
 rustc) printf 'fixture rustc only\\n'; exit 0 ;;
 cargo) shift 3 ;;
 *) exit 99 ;;
esac
case "$1" in
 tree)
  [[ "$*" == *"-p zkm-recursion-circuit"* && "$*" == *"--edges normal,build"* && "$*" == *"--locked"* && "$*" == *"--no-default-features"* ]] || exit 98
  printf 'zkm-recursion-circuit v2.1.0\\n'
  if [[ "$FIXTURE_MODE" == forbidden ]]; then printf 'zkm-recursion-gnark-ffi v2.1.0\\n'; fi
  ;;
 build)
  [[ "$*" == *"-p zkm-recursion-circuit"* && "$*" == *"--locked"* && "$*" == *"--no-default-features"* ]] || exit 97
  printf 'intentional fixture build failure\\n'
  exit 23
  ;;
 *) exit 96 ;;
esac
''')
    rustup.chmod(0o700)
    for mode, reason in (("forbidden", "Unexpected prover, Gnark, CUDA or guest-test dependency"),
                         ("allowed", "intentional fixture build failure")):
        result = subprocess.run(["bash", str(trial / "run.sh"), "normalize-min"], cwd=lab, env=dict(os.environ, HOME=str(home), FIXTURE_MODE=mode), capture_output=True, text=True)
        combined = result.stdout + result.stderr
        assert result.returncode != 0 and reason in combined, combined
        assert "Restored the pinned upstream lockfile." in combined
        assert lock.read_bytes() == original
        assert not run("git", "status", "--porcelain", "--untracked-files=no", cwd=upstream)
        assert old_trial.read_text() == "prior untracked trial\n"
        path = upstream / "crates/recursion/circuit/src/bin/tensor_program_profile"
        assert (path / "main.rs").read_bytes() == (HERE / "tensor_program_profile.rs").read_bytes()
        assert (path / "normalize_shapes.rs").read_bytes() == generated
        if mode == "forbidden":
            assert "intentional fixture build failure" not in combined
    print("Runner graph rejection and build failure both restore the lock; prior trial retained: PASS")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        generated = check_extractor(directory)
        print("Extractor marker/pin checks and exact-output refusal: PASS")
        check_runner(directory, generated)
