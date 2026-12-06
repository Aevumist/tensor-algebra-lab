#!/usr/bin/env python3
"""Pinned native CPU qualification using the existing isolated program-probe checkout."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REV = "d991994cb289fa335270f2b8f214132ddc1bc5f8"
NIGHTLY = "nightly-2026-09-17"
BEFORE = "75696a43b4ba84f015f102fbbc69dfa9293ca7e3"
AFTER = "89d9e310f241f7c3bb93ba96ba93e797e146da60"
PROFILE = "crates/pcs/src/shard_level/zerocheck_prover.rs"
ANCHORS = {
    PROFILE: "b542919ab0af1c063949491d8a066981322aa00a",
    "crates/pcs/src/shard_level/univariate_skip.rs": "b5fb19ce70c9b9aef22ae9ed7f16330ab3ce1f20",
    "crates/pcs/src/shard_level/zerocheck_poly.rs": "b3f7684c5a958066962644fed01383a1cebf2c74",
    "crates/pcs/src/shard_level/prover.rs": "5b111851dbacd7aea49b3097220f72b1ce7da520",
    "crates/pcs/src/shard_level/verifier.rs": "91a087ba2838d591ba25adcf8d1492b9f0b1cefe",
    "crates/pcs/src/prover.rs": "efa20e3938b98112859c9b1c6b20eb11ba1cd457",
    "crates/pcs/src/machine.rs": "ac14492b5901c3980480d7b8aeecc2ddacd49caa",
    "crates/pcs/src/test_harness.rs": "33d960e4dd8e7714cf8902f8fc7fe7c1773da7ba",
    "crates/pcs/src/jagged.rs": "1b51ae7dddd8e6a3c422b9ce6042b94db4c8508f",
    "crates/recursion/core/Cargo.toml": "3b9d977962db02baccfa840322654907e36dad5d",
    "crates/recursion/core/src/machine.rs": "0f9601f795762b04cc5701c955f2a55470eb1831",
    "crates/recursion/core/src/chips/alu_ext.rs": "3a9b6f01ad5a337b372cd7ea0ac09cf45ca22cd1",
    "crates/recursion/core/src/chips/poseidon2_wide/mod.rs": "389f86c5a35b2b4726cef3ae21f3426edb0f87af",
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def blob(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def instrument(data):
    require(blob(data) == ANCHORS[PROFILE], "unexpected zerocheck source")
    s = data.decode("utf-8")
    def replace(old, new):
        nonlocal s
        require(s.count(old) == 1, f"missing or repeated timing anchor: {old[:80]}")
        s = s.replace(old, new, 1)
    def start(name, indent):
        return f"{indent}let profile_{name} = std::time::Instant::now();\n"
    def wall(name):
        return f'    eprintln!("NATIVE_PHASE\\t{{{{\\"phase\\":\\"{name}\\",\\"us\\":{{}}}}}}", profile_{name}.elapsed().as_micros());\n'
    def chip(name, indent):
        return (f'{indent}eprintln!("NATIVE_PHASE\\t{{{{\\"phase\\":\\"{name}\\",\\"chip\\":\\"{{}}\\",'
                f'\\"rows\\":{{}},\\"us\\":{{}}}}}}", chips[chip_idx].name(), p.height, profile_{name}.elapsed().as_micros());\n')
    anchor = "    let skip_polys: Vec<crate::shard_level::types::UnivariatePolynomial<Challenge<SC>>> =\n"
    replace(anchor, start("skip_wall", "    ") + anchor)
    anchor = "                skip_round_poly::<Val<SC>, Challenge<SC>, A>(\n"
    replace(anchor, start("skip_chip", "                ") + "                let profile_result = " + anchor.lstrip())
    anchor = "                    &zeta,\n                )\n            })\n            .collect();\n"
    replace(anchor, "                    &zeta,\n                );\n" + chip("skip_chip", "                ") + "                profile_result\n            })\n            .collect();\n" + wall("skip_wall"))
    anchor = "    let zerocheck_polys: Vec<ZeroCheckPoly<Val<SC>, Challenge<SC>, Challenge<SC>, A>> = name_order\n"
    replace(anchor, start("fold_wall", "    ") + anchor)
    anchor = "            let h = p.height;\n"
    replace(anchor, start("fold_chip", "            ") + anchor)
    anchor = "            ZeroCheckPoly::<Val<SC>, Challenge<SC>, Challenge<SC>, A>::new(\n"
    replace(anchor, "            let profile_result = " + anchor.lstrip())
    anchor = "            .folded_rows()\n        })\n        .collect();\n"
    replace(anchor, "            .folded_rows();\n" + chip("fold_chip", "            ") + "            profile_result\n        })\n        .collect();\n" + wall("fold_wall"))
    anchor = "    let (mut sumcheck_proof, component_poly_evals) =\n"
    replace(anchor, start("binary_wall", "    ") + anchor)
    anchor = "        >(zerocheck_polys, challenger, post_claims, 1, lambda);\n"
    replace(anchor, anchor + wall("binary_wall"))
    return s.encode("utf-8")


def run(args):
    work = ROOT / ".local-env/ziren-program-profile"
    checkout = work / "ziren"
    target = work / "target"
    require(checkout.is_dir() and not checkout.is_symlink() and (checkout / ".git").is_dir(),
            "existing isolated program-probe checkout required; no automatic clone")
    def git(*a):
        return subprocess.check_output(["git", "-C", str(checkout), *a], text=True).strip()
    def status():
        return git("status", "--porcelain", "--untracked-files=no")
    def clean():
        require(git("rev-parse", "HEAD") == REV and status() == "", "upstream checkout drift or tracked changes")
    require(git("remote", "get-url", "origin") == "https://github.com/ProjectZKM/Ziren.git", "unexpected origin")
    clean()
    for path, sha in ANCHORS.items():
        require(git("rev-parse", f"HEAD:{path}") == sha and blob((checkout / path).read_bytes()) == sha, f"source anchor: {path}")
    trial = checkout / "crates/recursion/core/src/bin/tensor_native_proof.rs"
    require(not git("ls-files", "--", str(trial.relative_to(checkout))), "trial is tracked")
    require(not trial.is_symlink(), "trial path is a symlink")
    trial.parent.mkdir(parents=True, exist_ok=True)
    entry = (HERE / "main.rs").read_bytes()
    if trial.exists():
        require(trial.read_bytes() == entry, "existing trial differs; retained")
    else:
        with trial.open("xb") as f:
            f.write(entry)
    base = ROOT / "results/local/ziren-native-proof"
    base.mkdir(parents=True, exist_ok=True)
    out = Path(tempfile.mkdtemp(prefix="run.", dir=base))
    print(f"Local run: {out}", flush=True)
    env = dict(os.environ)
    for key in list(env):
        if key in {"RUSTUP_TOOLCHAIN", "RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_BUILD_TARGET", "CARGO_BUILD_RUSTFLAGS"} or key.startswith("CARGO_PROFILE_"):
            env.pop(key)
    env.update(PATH=str(Path.home()/".cargo/bin") + os.pathsep + env.get("PATH", ""),
               CARGO_HOME=str(work/"cargo"), CARGO_TARGET_DIR=str(target), CARGO_NET_GIT_FETCH_WITH_CLI="true")
    cargo = ["rustup", "run", NIGHTLY, "cargo"]
    subprocess.run(["rustup", "run", NIGHTLY, "rustc", "--version"], env=env, check=True)
    patch = HERE.parent / "ziren-program-profile/cargo-lock-zkm-cuda.patch"
    lock = checkout / "Cargo.lock"
    original_lock = lock.read_bytes()
    require(blob(original_lock) == BEFORE, "unexpected lockfile")
    source = checkout / PROFILE
    original_source = source.read_bytes()
    profiled = instrument(original_source)
    changes = []
    def restore():
        for path, old, newhash in reversed(changes):
            if path.read_bytes() == old:
                continue
            require(blob(path.read_bytes()) == newhash, f"unexpected edits; refusing to overwrite {path.name}")
            rel = str(path.relative_to(checkout))
            subprocess.run(["git", "-C", str(checkout), "diff", "--cached", "--quiet", "--", rel], check=True)
            path.write_bytes(old)
        changes.clear()
    def logged(cmd, path, child_env, cwd=checkout):
        print(f"Running {path.name}", flush=True)
        with path.open("wb") as f:
            subprocess.run(cmd, cwd=cwd, env=child_env, stdout=f, stderr=subprocess.STDOUT, check=True)
    try:
        subprocess.run(["git", "-C", str(checkout), "apply", "--check", str(patch)], check=True)
        changes.append((lock, original_lock, AFTER))
        subprocess.run(["git", "-C", str(checkout), "apply", str(patch)], check=True)
        require(blob(lock.read_bytes()) == AFTER and status() == "M Cargo.lock", "unexpected lock correction or tracked changes")
        logged(cargo + ["tree", "--locked", "--no-default-features", "-p", "zkm-recursion-core", "--edges", "normal,build", "--prefix", "none", "--format", "{p}"], out/"dependency-tree.txt", env)
        deps = (out/"dependency-tree.txt").read_text()
        require(not re.search(r"(?:^|\s)(?:zkm-prover|zkm-recursion-gnark-ffi|zkm-cuda|test-artifacts)(?:\s|$)", deps), "forbidden dependency in native CPU graph")
        cmd = cargo + ["build", "--locked", "--release", "--no-default-features", "-p", "zkm-recursion-core", "--bin", "tensor_native_proof", "-j", str(args.jobs)]
        logged(cmd, out/"build-plain.log", env)
        plain = out/"native-plain"
        shutil.copy2(target/"release/tensor_native_proof", plain)
        if args.mode == "both":
            require(status() == "M Cargo.lock", "build changed tracked files")
            changes.append((source, original_source, blob(profiled)))
            source.write_bytes(profiled)
            require(blob(source.read_bytes()) == blob(profiled), "profile source write mismatch")
            logged(cmd, out/"build-profile.log", env)
            profile_exe = out/"native-profile"
            shutil.copy2(target/"release/tensor_native_proof", profile_exe)
    finally:
        restore()
    clean()
    summary = {"schema":"native-cpu-baseline-v1", "upstream":REV, "geometry":args.geometry, "threads":args.threads,
               "mode":args.mode, "profile_source_blob":blob(profiled), "workloads":[]}
    def records(log, prefix):
        return [json.loads(line[len(prefix)+1:]) for line in log.splitlines() if line.startswith(prefix+"\t")]
    def single(log, prefix):
        r = records(log, prefix)
        require(len(r) == 1, f"expected exactly one {prefix} record")
        return r[0]
    def execute(exe, argv, log, profile=False):
        child = {"PATH":"/usr/bin:/bin", "LC_ALL":"C", "RAYON_NUM_THREADS":str(args.threads),
                 "RUST_LOG":"info,ziren::timing=debug" if profile else "off", "RUST_LOGGER":"flat"}
        timecmd = []
        if Path("/usr/bin/time").exists():
            timecmd = ["/usr/bin/time", "-l" if platform.system() == "Darwin" else "-v"]
        logged(timecmd + [str(exe), *map(str, argv)], log, child, out)
        return log.read_text(errors="replace")
    for workload in args.workloads:
        row = {"workload":workload, "runs":{}}
        baseline_vk = None
        for kind, exe in [("plain", plain)] + ([("profile", profile_exe)] if args.mode == "both" else []):
            directory = out/f"{workload}-{kind}"
            directory.mkdir()
            log = execute(exe, ["prove", workload, args.geometry, directory], directory/"prove.log", kind == "profile")
            result = single(log, "NATIVE_PROVE")
            require(result["workload"] == workload and result["geometry"] == args.geometry and result["upstream"] == REV, "proof report mismatch")
            require(hashlib.sha256((directory/"proof.bin").read_bytes()).hexdigest() == result["proof_sha256"], "proof digest mismatch")
            if baseline_vk is None:
                baseline_vk = directory/"vk.bin"
            verified = single(execute(plain, ["verify", args.geometry, directory/"proof.bin", baseline_vk], directory/"verify.log"), "NATIVE_VERIFY")
            require(verified["proof_sha256"] == result["proof_sha256"] and verified["rejections"] == 2, "verification mismatch")
            phases = records(log, "NATIVE_PHASE")
            if kind == "profile":
                walls = [p["phase"] for p in phases if "chip" not in p]
                require(sorted(walls) == ["binary_wall", "fold_wall", "skip_wall"], "incomplete wall timing")
                for phase in ("skip_chip", "fold_chip"):
                    names = [p["chip"] for p in phases if p["phase"] == phase]
                    require(sorted(names) == sorted(result["chip_heights"]), f"incomplete {phase} timing")
            else:
                require(not phases, "plain binary unexpectedly instrumented")
            rss = re.search(r"(?m)^\s*(\d+)\s+maximum resident set size\s*$", log)
            rss_kb = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", log)
            peak = int(rss[1]) if rss else int(rss_kb[1])*1024 if rss_kb else None
            row["runs"][kind] = {"prove":result, "verify":verified, "peak_rss_bytes":peak, "phases":phases,
                "upstream_phase_log":[l for l in log.splitlines() if "shard phase done" in l or ("shard phase{" in l and "time.busy" in l)]}
        if args.mode == "both":
            a, b = (row["runs"][k]["prove"] for k in ("plain", "profile"))
            require(all(a[k] == b[k] for k in ("program_sha256", "protocol_profile", "commitment_sha256", "chip_heights")), "matched program or commitment mismatch")
            row["same_skip_bytes"] = a["skip_sha256"] == b["skip_sha256"]
            row["same_proof_bytes"] = a["proof_sha256"] == b["proof_sha256"]
        summary["workloads"].append(row)
        (out/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    clean()
    print(json.dumps(summary, indent=2))
    print(f"Review locally before sharing: {out/'summary.json'}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workloads", nargs="+", choices=["four-ops", "mixed"], default=["four-ops", "mixed"])
    p.add_argument("--threads", type=int, choices=[1, 2, 4, 8], default=4)
    p.add_argument("--jobs", type=int, choices=[1, 2, 3, 4], default=2)
    p.add_argument("--geometry", choices=["dynamic", "class0"], default="dynamic")
    p.add_argument("--mode", choices=["plain", "both"], default="both")
    args = p.parse_args()
    require(len(set(args.workloads)) == len(args.workloads), "duplicate workload")
    os.umask(0o077)
    work = ROOT/".local-env/ziren-program-profile"
    require(work.is_dir() and not work.is_symlink(), "existing isolated program-probe directory required")
    with (work/"native-proof.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)


if __name__ == "__main__":
    main()
