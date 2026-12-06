#!/usr/bin/env python3
"""Matched native CPU grind study; reuses the qualified public proof fixture."""
import argparse
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("native_baseline", HERE.parent/"ziren-native-proof/run.py")
base = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(base)
ROOT, REV, NIGHTLY, BEFORE, AFTER = base.ROOT, base.REV, base.NIGHTLY, base.BEFORE, base.AFTER
blob, require = base.blob, base.require
GRIND = "crates/pcs/src/whir/grind.rs"
GKR = "crates/pcs/src/shard_level/row_gkr/top_level.rs"
PCS = "crates/pcs/src/jagged_pcs.rs"
ANCHORS = {
    **base.ANCHORS,
    GRIND:"382ba25eaced5710d30d6a7520f9a07f7d0e8f06",
    GKR:"2e0a198c49c068f901d9a0d1acf2ff431693de55",
    PCS:"f8c6a9a04fcc8bcfbdbe7f3cddf2ec4f49c36457",
    "crates/pcs/src/logup_gkr.rs":"17204c56c88902eb33a90787aa1c5dcc3e839d5d",
    "crates/pcs/src/whir/stacked.rs":"8c39bc68d60690c70a78f88589d8993bc6ca9569",
    "crates/pcs/src/shard_level/row_gkr/round.rs":"aaf071a0b46a6664122e41b8a4f81b6b552b1f2c",
}
P3_REV = "5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091"
P3_ANCHORS = {
    "challenger/src/duplex_challenger.rs":"2223e6bd6914c9e574567146136ffc692568da0a",
    "challenger/src/grinding_challenger.rs":"4992f76b8b67c238d6d7e425580f97ccbc6e2470",
    "maybe-rayon/src/search.rs":"99fa2052b92dfc628d8d6ecb7c731160081dd3a7",
    "maybe-rayon/src/lib.rs":"ce378e4805b471b5d21819378131e25f5de4a85c",
}
MODES = ("reference","ordered-clone","ordered-scalar","ordered-packed")


def overlay(rel, data):
    require(blob(data)==ANCHORS[rel], "source drift: "+rel)
    s=data.decode("utf-8")
    def rep(a,b):
        nonlocal s
        require(s.count(a)==1,"nonunique source marker: "+a[:70])
        s=s.replace(a,b,1)
    def start(name,indent):
        return f"{indent}let lab_{name} = std::time::Instant::now();\n"
    def end(name,indent):
        return f'{indent}eprintln!("NATIVE_DETAIL\\t{{{{\\"phase\\":\\"{name}\\",\\"us\\":{{}}}}}}", lab_{name}.elapsed().as_micros());\n'
    if rel==GRIND:
        rep("pub(crate) fn accelerated_grind<C>(","fn lab_original_accelerated_grind<C>(")
        rep("pub(crate) fn deterministic_grind<F, C>(","fn lab_original_deterministic_grind<F, C>(")
        s+="\n"+(HERE/"grind_trial.rs").read_text()
    elif rel==GKR:
        for phase,span in [("gkr_build","first"),("gkr_layers","layers"),("gkr_extract","extract")]:
            a=f"    let _{span}_span = tracing::info_span!"
            rep(a,start(phase,"    ")+a)
            a=f"    drop(_{span}_span);"
            rep(a,a+"\n"+end(phase,"    "))
    elif rel==PCS:
        a='            let _red_span = tracing::info_span!("jagged_sumcheck_reduce").entered();'
        rep(a,start("pcs_reduce","            ")+a)
        a="            crate::jagged_long::prove_jagged_reduction_hadamard_poly(hp, challenger)\n"
        rep(a,"            let lab_result = "+a.lstrip().rstrip()+";\n"+end("pcs_reduce","            ")+"            lab_result\n")
        a="        let open = |extended_eval_point: Vec<InnerChallenge>, challenger: &mut Challenger| {\n            open_whir_rounds::<Challenger, MT, D>("
        rep(a,a.split("\n")[0]+"\n"+start("pcs_whir","            ")+"            let lab_result = open_whir_rounds::<Challenger, MT, D>(")
        a="                profile,\n            )\n        };"
        rep(a,"                profile,\n            );\n"+end("pcs_whir","            ")+"            lab_result\n        };")
    else:
        raise ValueError(rel)
    return s.encode("utf-8")


def run(args):
    work=ROOT/".local-env/ziren-program-profile"
    checkout=work/"ziren"
    target=work/"target"
    require(checkout.is_dir() and not checkout.is_symlink() and (checkout/".git").is_dir(),"existing isolated checkout required")
    def git(*a,cwd=checkout):
        return subprocess.check_output(["git","-C",str(cwd),*a],text=True).strip()
    def status():
        return git("status","--porcelain","--untracked-files=no")
    def clean():
        require(git("rev-parse","HEAD")==REV and status()=="","checkout drift or tracked changes")
    require(git("remote","get-url","origin")=="https://github.com/ProjectZKM/Ziren.git","unexpected origin")
    clean()
    for path,sha in ANCHORS.items():
        require(git("rev-parse",f"HEAD:{path}")==sha and blob((checkout/path).read_bytes())==sha,"source anchor: "+path)
    trial=checkout/"crates/recursion/core/src/bin/tensor_native_proof.rs"
    require(not trial.is_symlink() and not git("ls-files","--",str(trial.relative_to(checkout))),"unexpected binary entry")
    trial.parent.mkdir(parents=True,exist_ok=True)
    entry=(HERE.parent/"ziren-native-proof/main.rs").read_bytes()
    if trial.exists():
        require(trial.read_bytes()==entry,"existing trial differs; retained")
    else:
        with trial.open("xb") as f: f.write(entry)
    dest=ROOT/"results/local/ziren-grind-study"
    dest.mkdir(parents=True,exist_ok=True)
    out=Path(tempfile.mkdtemp(prefix="run.",dir=dest))
    print("Local run:",out,flush=True)
    env=dict(os.environ)
    for key in list(env):
        if key in {"RUSTUP_TOOLCHAIN","RUSTFLAGS","CARGO_ENCODED_RUSTFLAGS","CARGO_BUILD_TARGET","CARGO_BUILD_RUSTFLAGS"} or key.startswith("CARGO_PROFILE_"):
            env.pop(key)
    env.update(PATH=str(Path.home()/".cargo/bin")+os.pathsep+env.get("PATH",""),CARGO_HOME=str(work/"cargo"),CARGO_TARGET_DIR=str(target),CARGO_NET_GIT_FETCH_WITH_CLI="true")
    cargo=["rustup","run",NIGHTLY,"cargo"]
    subprocess.run(["rustup","run",NIGHTLY,"rustc","--version"],env=env,check=True)
    lock=checkout/"Cargo.lock"
    old_lock=lock.read_bytes()
    require(blob(old_lock)==BEFORE,"unexpected lockfile")
    patch=HERE.parent/"ziren-program-profile/cargo-lock-zkm-cuda.patch"
    edits=[(checkout/p,(checkout/p).read_bytes(),overlay(p,(checkout/p).read_bytes())) for p in (GRIND,GKR,PCS)]
    changes=[]
    def restore():
        require(git("rev-parse","HEAD")==REV,"checkout moved during build")
        for path,old,newhash in reversed(changes):
            if path.read_bytes()==old: continue
            require(blob(path.read_bytes())==newhash,"unexpected edit; retained: "+path.name)
            subprocess.run(["git","-C",str(checkout),"diff","--cached","--quiet","--",str(path.relative_to(checkout))],check=True)
            path.write_bytes(old)
        changes.clear()
    def logged(cmd,path,child_env,cwd=checkout):
        print("Running",path.parent.name+"/"+path.name,flush=True)
        with path.open("wb") as f:
            subprocess.run(cmd,cwd=cwd,env=child_env,stdout=f,stderr=subprocess.STDOUT,check=True)
    try:
        subprocess.run(["git","-C",str(checkout),"apply","--check",str(patch)],check=True)
        changes.append((lock,old_lock,AFTER))
        subprocess.run(["git","-C",str(checkout),"apply",str(patch)],check=True)
        require(blob(lock.read_bytes())==AFTER and status()=="M Cargo.lock","unexpected lock correction")
        logged(cargo+["tree","--locked","--no-default-features","-p","zkm-recursion-core","--edges","normal,build","--prefix","none","--format","{p}"],out/"dependency-tree.txt",env)
        deps=(out/"dependency-tree.txt").read_text()
        require(not re.search(r"(?:^|\s)(?:zkm-prover|zkm-recursion-gnark-ffi|zkm-cuda|test-artifacts)(?:\s|$)",deps),"forbidden native dependency")
        # Inspect only the isolated Cargo cache; do not modify dependency checkouts.
        p3=[]
        for candidate in (work/"cargo/git/checkouts").glob("*/*"):
            if not candidate.is_dir() or not (candidate/"challenger/src/grinding_challenger.rs").is_file(): continue
            if git("rev-parse","HEAD",cwd=candidate)==P3_REV:
                p3.append(candidate)
        require(len(p3)==1,"expected one pinned Plonky3 checkout")
        for p,sha in P3_ANCHORS.items():
            require(blob((p3[0]/p).read_bytes())==sha and git("rev-parse",f"HEAD:{p}",cwd=p3[0])==sha,"Plonky3 source drift: "+p)
        require(git("status","--porcelain","--untracked-files=no",cwd=p3[0])=="","tracked dependency edits")
        cmd=cargo+["build","--locked","--release","--no-default-features","-p","zkm-recursion-core","--bin","tensor_native_proof","-j",str(args.jobs)]
        logged(cmd,out/"build-plain.log",env)
        plain=out/"native-plain"
        shutil.copy2(target/"release/tensor_native_proof",plain)
        require(status()=="M Cargo.lock","plain build changed tracked files")
        for path,old,new in edits:
            require(path.read_bytes()==old,"source changed before overlay")
            changes.append((path,old,blob(new)))
            path.write_bytes(new)
        logged(cmd,out/"build-study.log",env)
        study=out/"native-study"
        shutil.copy2(target/"release/tensor_native_proof",study)
    finally:
        restore()
    clean()
    summary={"schema":"native-grind-study-v1","upstream":REV,"plonky3":P3_REV,"geometry":"dynamic",
             "threads":args.threads,"repeats":args.repeats,
             "overlay_blobs":{str(p.relative_to(checkout)):blob(n) for p,_,n in edits},"workloads":[]}
    def records(log,prefix):
        return [json.loads(l[len(prefix)+1:]) for l in log.splitlines() if l.startswith(prefix+"\t")]
    def one(log,prefix):
        vals=records(log,prefix)
        require(len(vals)==1,"expected one "+prefix)
        return vals[0]
    def execute(exe,argv,path,mode):
        child={"PATH":"/usr/bin:/bin","LC_ALL":"C","RAYON_NUM_THREADS":str(args.threads),"RUST_LOG":"info,ziren::timing=debug" if mode else "off","RUST_LOGGER":"flat"}
        if mode: child["ZIREN_LAB_GRIND"]=mode
        timecmd=["/usr/bin/time","-l" if platform.system()=="Darwin" else "-v"] if Path("/usr/bin/time").exists() else []
        logged(timecmd+[str(exe),*map(str,argv)],path,child,out)
        return path.read_text(errors="replace")
    def sample(workload,mode,label,oracle=None):
        directory=out/f"{workload}-{label}"
        directory.mkdir()
        log=execute(plain if mode is None else study,["prove",workload,"dynamic",directory],directory/"prove.log",mode)
        p=one(log,"NATIVE_PROVE")
        require(p["workload"]==workload and p["geometry"]=="dynamic" and p["upstream"]==REV,"prove identity mismatch")
        proof=directory/"proof.bin"
        require(hashlib.sha256(proof.read_bytes()).hexdigest()==p["proof_sha256"],"proof digest mismatch")
        vk=directory/"vk.bin" if oracle is None else oracle[1]
        v=one(execute(plain,["verify","dynamic",proof,vk],directory/"verify.log",None),"NATIVE_VERIFY")
        require(v["proof_sha256"]==p["proof_sha256"] and v["rejections"]==2,"independent verifier mismatch")
        if oracle is not None:
            q=oracle[0]
            require(all(p[k]==q[k] for k in ("program_sha256","protocol_profile","commitment_sha256","chip_heights","skip_sha256","proof_sha256","proof_bytes")),"proof bytes or statement differ")
        grinds=records(log,"NATIVE_GRIND")
        detail=records(log,"NATIVE_DETAIL")
        tests=records(log,"NATIVE_GRIND_TEST")
        if mode:
            g=[x for x in grinds if x["kind"]=="logup"]
            require(len(g)==1 and g[0]["mode"]==mode and g[0]["bits"]==22 and g[0]["pool_threads"]==args.threads,"missing/mismatched LogUp grind")
            require(any(x["kind"]=="whir" and x["bits"]==22 for x in grinds),"WHIR grinding not measured")
            require(sorted(x["phase"] for x in detail)==["gkr_build","gkr_extract","gkr_layers","pcs_reduce","pcs_whir"],"incomplete subphase timing")
            require((len(tests)==1 and tests[0]["checks"]==960) if mode=="shadow" else not tests,"self-test mismatch")
        else:
            require(not grinds and not detail and not tests,"plain binary instrumented")
        rss=re.search(r"(?m)^\s*(\d+)\s+maximum resident set size\s*$",log)
        rss_kb=re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)",log)
        peak=int(rss[1]) if rss else int(rss_kb[1])*1024 if rss_kb else None
        row={"label":label,"mode":mode or "plain","prove":p,"verify":v,"peak_rss_bytes":peak,"grinds":grinds,"detail":detail,"selftest":tests,
             "upstream_phase_log":[l for l in log.splitlines() if "shard phase done" in l or "whir opening" in l or ("shard phase" in l and "time.busy" in l)]}
        return row,vk
    for workload in args.workloads:
        plain_row,vk=sample(workload,None,"plain")
        oracle=(plain_row["prove"],vk)
        shadow,_=sample(workload,"shadow","shadow",oracle)
        row={"workload":workload,"plain":plain_row,"shadow":shadow,"samples":[]}
        for rep in range(args.repeats):
            order=MODES[rep%len(MODES):]+MODES[:rep%len(MODES)]
            # Independent processes, rotated order; no same-source timing is
            # inferred from plain vs instrumented. Preserve every sample.
            for mode in order:
                result,_=sample(workload,mode,f"r{rep}-{mode}",oracle)
                result["repeat"]=rep
                row["samples"].append(result)
        refs={x["repeat"]:x for x in row["samples"] if x["mode"]=="reference"}
        row["medians"]={}
        for mode in MODES:
            vals=[x for x in row["samples"] if x["mode"]==mode]
            def g(r): return next(x["us"] for x in r["grinds"] if x["kind"]=="logup")
            row["medians"][mode]={"prove_us":statistics.median(x["prove"]["prove_us"] for x in vals),
                                  "gkr_grind_us":statistics.median(g(x) for x in vals),
                                  "paired_prove_ratio":statistics.median(x["prove"]["prove_us"]/refs[x["repeat"]]["prove"]["prove_us"] for x in vals),
                                  "paired_grind_ratio":statistics.median(g(x)/max(1,g(refs[x["repeat"]])) for x in vals)}
        summary["workloads"].append(row)
        (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    clean()
    compact={"schema":summary["schema"],"threads":args.threads,"workloads":[{"workload":w["workload"],"medians":w["medians"],"reference_detail":next(s["detail"] for s in w["samples"] if s["mode"]=="reference"),"reference_grinds":next(s["grinds"] for s in w["samples"] if s["mode"]=="reference"),"selftest":w["shadow"]["selftest"],"all_proof_bytes_match":True} for w in summary["workloads"]]}
    print(json.dumps(compact,indent=2))
    print("Complete local report:",out/"summary.json")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--threads",type=int,choices=[1,2,4,8],default=4)
    p.add_argument("--jobs",type=int,choices=[1,2,3,4],default=2)
    p.add_argument("--repeats",type=int,choices=[1,2,3,4,5],default=3)
    p.add_argument("--workloads",nargs="+",choices=["four-ops","mixed"],default=["four-ops","mixed"])
    args=p.parse_args()
    require(len(set(args.workloads))==len(args.workloads),"duplicate workload")
    os.umask(0o077)
    work=ROOT/".local-env/ziren-program-profile"
    require(work.is_dir() and not work.is_symlink(),"existing isolated checkout required")
    with (work/"native-proof.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run(args)


if __name__=="__main__":
    main()
