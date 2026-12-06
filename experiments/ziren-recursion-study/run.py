#!/usr/bin/env python3
"""Valid-child Normalize qualification using the existing isolated Rust cache."""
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
import sys

HERE=Path(__file__).resolve().parent
WHIR=HERE.parent/"ziren-whir-study"
sys.path.insert(0,str(WHIR))
SPEC=importlib.util.spec_from_file_location("whir_study",WHIR/"run.py")
prior=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(prior)
import stir_overlay
import encoding_overlay
ROOT,REV,NIGHTLY,BEFORE,AFTER=prior.ROOT,prior.REV,prior.NIGHTLY,prior.BEFORE,prior.AFTER
blob,require=prior.blob,prior.require
GRIND,GKR,PCS,SUMCHECK,STACKED=prior.GRIND,prior.GKR,prior.PCS,prior.SUMCHECK,prior.STACKED
P3_REV,P3_ANCHORS=prior.P3_REV,prior.P3_ANCHORS
STIR_P3_ANCHORS,ENCODING_P3_ANCHORS=prior.STIR_P3_ANCHORS,prior.ENCODING_P3_ANCHORS
CORE_LIB="crates/recursion/core/src/lib.rs"
ANCHORS={
    **prior.ANCHORS,
    CORE_LIB:"e0d10d27b5ced80da25a69e0c29476952c524b1b",
    "crates/recursion/core/Cargo.toml":"3b9d977962db02baccfa840322654907e36dad5d",
    "crates/recursion/core/src/runtime/program.rs":"cbcdd160ff24f44700fe5c978a3220dfebd8244a",
    "crates/recursion/circuit/Cargo.toml":"7a000e604e715a21a3525e5c2d52ee5416c115ed",
    "crates/recursion/circuit/src/machine/programs.rs":"33831093bcf2f42979fff9ae1d578014bf9f9cb2",
    "crates/recursion/circuit/src/machine/core_jagged.rs":"d3a00acb7cd542db78a9d870e619f9c77e7f0788",
    "crates/recursion/circuit/src/witness/stark.rs":"7eeb516e0b40067dd8ddc9ee2d5ef402cba07b68",
    "crates/recursion/circuit/src/witness/mod.rs":"efa83ab435370d8766c8812a5d40742a9e232544",
    "crates/core/executor/src/programs.rs":"218205563341580aa6e0137372f75fc1df2fc68b",
    "crates/core/executor/src/program.rs":"76416b3d3ba67add099bbaebdfd6f0ed1835f808",
    "crates/pcs/src/air/public_values.rs":"fc019a1a28b054f807ad992d1ea69fa94f3789e6",
    "crates/core/machine/src/utils/prove.rs":"8bdf1565aae916db930682c67be01ca32617c6ac",
    "crates/core/machine/src/mips/mod.rs":"15a0ed8929cbd54e974feb041ba4fa4df18d6a96",
    "crates/pcs/src/profile.rs":"d81547623bce2cb5955710491b93811a296b52b8",
    "crates/recursion/compiler/src/config.rs":"bd8161ea8229c05f6a1c9117d3b814f45418ce9d",
    "crates/core/machine/src/utils/test_harness.rs":"6658568a761dd4c4974567494946a2be6e692a9a",
    "crates/prover/src/compress.rs":"bde3b1c15e14c7a37eb21d0a62d92d842e0f6ada",
}
overlay=prior.overlay
MODES=("reference","optimized","reference-aa")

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
    trial=checkout/"crates/recursion/circuit/src/bin/tensor_normalize_proof.rs"
    require(not trial.is_symlink() and not git("ls-files","--",str(trial.relative_to(checkout))),"unexpected binary entry")
    trial.parent.mkdir(parents=True,exist_ok=True)
    entry=(HERE/"main.rs").read_bytes()
    if trial.exists():
        current=trial.read_bytes()
        if current!=entry:
            # Only migrate the exact previous generated trial. Never overwrite
            # unknown local edits, tracked sources or an unrelated entry.
            previous=subprocess.check_output(["git","-C",str(ROOT),"show",
                "a2b1f71afd8159516e30f3c1baabf949d1851f78a7bb5b2729251dd8e6b70df2:experiments/ziren-recursion-study/main.rs"])
            require(current==previous,"existing trial differs from known generated entry; retained")
            trial.write_bytes(entry)
    else:
        with trial.open("xb") as f: f.write(entry)
    dest=ROOT/"results/local/ziren-recursion-study"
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
    edits=[(checkout/p,(checkout/p).read_bytes(),overlay(p,(checkout/p).read_bytes())) for p in (GRIND,GKR,PCS,SUMCHECK,STACKED)]
    edits=[(p,old,encoding_overlay.extend(stir_overlay.extend(new,require),require)
            if str(p.relative_to(checkout))==STACKED else new) for p,old,new in edits]
    # Re-export already linked serialization/hash crates for the standalone
    # circuit binary. No manifest or dependency lock changes beyond the
    # prior reviewed correction. Both builds have exactly these exports.
    lib=checkout/CORE_LIB
    lib_old=lib.read_bytes()
    lib_new=lib_old+b"\n#[doc(hidden)] pub use bincode as lab_bincode;\n#[doc(hidden)] pub use sha2 as lab_sha2;\n"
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
            try:
                subprocess.run(cmd,cwd=cwd,env=child_env,stdout=f,stderr=subprocess.STDOUT,check=True)
            except subprocess.CalledProcessError:
                print("Failed; inspect the local log:",path,flush=True)
                raise
    try:
        subprocess.run(["git","-C",str(checkout),"apply","--check",str(patch)],check=True)
        changes.append((lock,old_lock,AFTER))
        subprocess.run(["git","-C",str(checkout),"apply",str(patch)],check=True)
        require(blob(lock.read_bytes())==AFTER and status()=="M Cargo.lock","unexpected lock correction")
        logged(cargo+["tree","--locked","--no-default-features","-p","zkm-recursion-circuit","--edges","normal,build","--prefix","none","--format","{p}"],out/"dependency-tree.txt",env)
        deps=(out/"dependency-tree.txt").read_text()
        require(not re.search(r"(?:^|\s)(?:zkm-prover|zkm-recursion-gnark-ffi|zkm-cuda|test-artifacts)(?:\s|$)",deps),"forbidden native dependency")
        # Inspect only the isolated Cargo cache; do not modify dependency checkouts.
        p3=[]
        for candidate in (work/"cargo/git/checkouts").glob("*/*"):
            if not candidate.is_dir() or not (candidate/"challenger/src/grinding_challenger.rs").is_file(): continue
            if git("rev-parse","HEAD",cwd=candidate)==P3_REV:
                p3.append(candidate)
        require(len(p3)==1,"expected one pinned Plonky3 checkout")
        p3_anchors={**P3_ANCHORS,**STIR_P3_ANCHORS,**ENCODING_P3_ANCHORS}
        for p,sha in p3_anchors.items():
            require(blob((p3[0]/p).read_bytes())==sha and git("rev-parse",f"HEAD:{p}",cwd=p3[0])==sha,"Plonky3 source drift: "+p)
        require(git("status","--porcelain","--untracked-files=no",cwd=p3[0])=="","tracked dependency edits")
        changes.append((lib,lib_old,blob(lib_new)))
        lib.write_bytes(lib_new)
        plain_status=status()
        require({line.strip() for line in plain_status.splitlines()}=={"M Cargo.lock","M "+CORE_LIB},"unexpected harness changes")
        cmd=cargo+["build","--locked","--release","--no-default-features","-p","zkm-recursion-circuit","--bin","tensor_normalize_proof","-j",str(args.jobs)]
        logged(cmd,out/"build-plain.log",env)
        plain=out/"native-plain"
        shutil.copy2(target/"release/tensor_normalize_proof",plain)
        require(status()==plain_status,"plain build changed tracked files")
        for path,old,new in edits:
            require(path.read_bytes()==old,"source changed before overlay")
            changes.append((path,old,blob(new)))
            path.write_bytes(new)
        logged(cmd,out/"build-study.log",env)
        study=out/"native-study"
        shutil.copy2(target/"release/tensor_normalize_proof",study)
    finally:
        restore()
    clean()
    def records(log,prefix):
        return [json.loads(l[len(prefix)+1:]) for l in log.splitlines() if l.startswith(prefix+"\t")]
    def one(log,prefix):
        values=records(log,prefix)
        require(len(values)==1,"expected one "+prefix)
        return values[0]
    def execute(exe,argv,path,mode=None):
        child={"PATH":"/usr/bin:/bin","LC_ALL":"C","RAYON_NUM_THREADS":str(args.threads),
               "RUST_LOG":"info,ziren::timing=debug" if mode else "off","RUST_LOGGER":"flat"}
        if mode:
            opt=mode=="optimized"
            child.update(ZIREN_LAB_GRIND="ordered-packed" if opt else "reference",
                         ZIREN_LAB_WHIR="marginal" if opt else "reference",
                         ZIREN_LAB_STIR="rows" if opt else "reference",
                         ZIREN_LAB_ENCODE="planes-padded" if opt else "reference")
        timecmd=["/usr/bin/time","-l" if platform.system()=="Darwin" else "-v"] if Path("/usr/bin/time").exists() else []
        logged(timecmd+[str(exe),*map(str,argv)],path,child,out)
        return path.read_text(errors="replace")
    def digest(p):
        h=hashlib.sha256()
        with p.open("rb") as f:
            for chunk in iter(lambda:f.read(1024*1024),b""):
                h.update(chunk)
        return h.hexdigest()
    fixture=out/"fixture"
    fixture.mkdir()
    prep=one(execute(plain,["prepare",fixture],fixture/"prepare.log"),"NATIVE_PREPARE")
    require(prep["core_shards"]>0 and prep["is_complete"] is False and prep["witness_blocks"]>0
            and prep["instructions"]>100000 and prep["start_pc"]==0x00400000,
            "missing actual normalization fixture or invalid entry PC")
    frozen={name:digest(fixture/name) for name in
            ("core-proof.bin","core-vk.bin","normalize-input.bin","program.bin","witness.bin")}
    summary={"schema":"native-valid-child-normalize-v1","upstream":REV,"plonky3":P3_REV,
             "geometry":args.geometry,"threads":args.threads,"repeats":args.repeats,
             "fixture":prep,"fixture_files":frozen,
             "overlay_blobs":{str(p.relative_to(checkout)):blob(n) for p,_,n in edits},
             "samples":[]}
    def save():
        (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    save()
    def sample(mode,label,oracle=None):
        require(all(digest(fixture/n)==h for n,h in frozen.items()),"frozen fixture changed")
        directory=out/label
        directory.mkdir()
        log=execute(study if mode else plain,["prove",args.geometry,fixture,directory],directory/"prove.log",mode)
        p=one(log,"NATIVE_NORMALIZE")
        require(p["geometry"]==args.geometry and p["program_sha256"]==prep["program_sha256"]
                and p["instructions"]==prep["instructions"] and p["witness_blocks"]==prep["witness_blocks"],
                "program/witness identity mismatch")
        proof=directory/"proof.bin"
        require(digest(proof)==p["proof_sha256"],"proof digest mismatch")
        vk=oracle[1] if oracle else directory/"vk.bin"
        v=one(execute(plain,["verify",args.geometry,proof,vk],directory/"verify.log"),"NATIVE_NORMALIZE_VERIFY")
        require(v["proof_sha256"]==p["proof_sha256"] and v["rejections"]==2,"verification mismatch")
        if oracle:
            q=oracle[0]
            require(all(p[k]==q[k] for k in ("program_sha256","chip_heights","proof_sha256","proof_bytes","vk_identity")),
                    "proof/VK mismatch")
        detail=records(log,"NATIVE_DETAIL")
        grinds=records(log,"NATIVE_GRIND")
        whir=records(log,"NATIVE_WHIR_PATH")
        stir=records(log,"NATIVE_STIR_PATH")
        enc=records(log,"NATIVE_ENCODING")
        initial=records(log,"NATIVE_INITIAL_COMMIT")
        if mode:
            opt=mode=="optimized"
            require(sorted(x["phase"] for x in detail)==["gkr_build","gkr_extract","gkr_layers","pcs_reduce","pcs_whir"],"missing phase diagnostics")
            g=[x for x in grinds if x["kind"]=="logup"]
            require(len(g)==1 and g[0]["bits"]==22 and g[0]["mode"]==("ordered-packed" if opt else "reference")
                    and g[0]["pool_threads"]==args.threads,"grind path mismatch")
            require(len(whir)==1 and whir[0]["lsh"]==21 and whir[0]["marginal"]==opt
                    and whir[0]["mode"]==("marginal" if opt else "reference"),"WHIR path mismatch")
            require(len(stir)==1 and stir[0]["path"]==("rows" if opt else "reference"),"STIR path mismatch")
            require([x["round"] for x in enc]==[0,1] and all(x["path"]==("planes-padded" if opt else "reference") for x in enc),"encoding path mismatch")
            require(len(initial)>=2,"missing trace commit timing")
        else:
            require(not(detail or grinds or whir or stir or enc or initial),"plain algorithm unexpectedly instrumented")
        rss=re.search(r"(?m)^\s*(\d+)\s+maximum resident set size\s*$",log)
        rss_kb=re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)",log)
        peak=int(rss[1]) if rss else int(rss_kb[1])*1024 if rss_kb else None
        row={"mode":mode or "plain","prove":p,"verify":v,"peak_rss_bytes":peak,
             "detail":detail,"grinds":grinds,"whir":whir,"stir":stir,"encoding":enc,"initial_commit":initial,
             "phase_log":[l for l in log.splitlines() if "shard phase done" in l or "whir opening" in l]}
        return row,vk
    plain_row,vk=sample(None,"plain")
    summary["plain"]=plain_row
    save()
    oracle=(plain_row["prove"],vk)
    for rep in range(args.repeats):
        order=MODES[rep%len(MODES):]+MODES[:rep%len(MODES)]
        for mode in order:
            row,_=sample(mode,f"r{rep}-{mode}",oracle)
            row["repeat"]=rep
            summary["samples"].append(row)
            save()
    refs={r["repeat"]:r for r in summary["samples"] if r["mode"]=="reference"}
    medians={}
    for mode in MODES:
        rows=[r for r in summary["samples"] if r["mode"]==mode]
        def prove(r): return r["prove"]["prove_us"]
        def total(r): return r["prove"]["total_to_proof_us"]
        def phase(r,n): return next(d["us"] for d in r["detail"] if d["phase"]==n)
        medians[mode]={"prove_us":statistics.median(prove(r) for r in rows),
                       "total_to_proof_us":statistics.median(total(r) for r in rows),
                       "setup_us":statistics.median(r["prove"]["setup_us"] for r in rows),
                       "runtime_us":statistics.median(r["prove"]["runtime_us"] for r in rows),
                       "paired_prove_ratio":statistics.median(prove(r)/refs[r["repeat"]]["prove"]["prove_us"] for r in rows),
                       "paired_total_ratio":statistics.median(total(r)/total(refs[r["repeat"]]) for r in rows),
                       "peak_rss_bytes":statistics.median(r["peak_rss_bytes"] for r in rows) if all(r["peak_rss_bytes"] is not None for r in rows) else None,
                       "gkr_grind_us":statistics.median(next(x["us"] for x in r["grinds"] if x["kind"]=="logup") for r in rows),
                       "whir_us":statistics.median(phase(r,"pcs_whir") for r in rows),
                       "encoding_us":statistics.median(sum(x["encode_us"] for x in r["encoding"]) for r in rows),
                       "merkle_us":statistics.median(sum(x["merkle_us"] for x in r["encoding"]) for r in rows)}
    summary["medians"]=medians
    summary["all_proof_bytes_match"]=True
    save()
    clean()
    compact={"schema":summary["schema"],"geometry":args.geometry,"threads":args.threads,
             "fixture":prep,"chip_heights":plain_row["prove"]["chip_heights"],
             "proof_bytes":plain_row["prove"]["proof_bytes"],"medians":medians,
             "paths":{mode:next({k:r[k] for k in ("whir","stir","encoding","initial_commit","detail","phase_log")}
                 for r in summary["samples"] if r["mode"]==mode) for mode in ("reference","optimized")},
             "all_proof_bytes_match":True}
    print(json.dumps(compact,indent=2))
    print("Complete local report:",out/"summary.json")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--threads",type=int,choices=[1,2,4,8],default=4)
    p.add_argument("--jobs",type=int,choices=[1,2,3,4],default=2)
    p.add_argument("--repeats",type=int,choices=[1,2,3,4,5],default=3)
    p.add_argument("--geometry",choices=["dynamic","class0"],default="dynamic")
    args=p.parse_args()
    os.umask(0o077)
    work=ROOT/".local-env/ziren-program-profile"
    require(work.is_dir() and not work.is_symlink(),"existing isolated checkout required")
    with (work/"native-proof.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run(args)

if __name__=="__main__":
    main()
