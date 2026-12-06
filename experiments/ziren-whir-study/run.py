#!/usr/bin/env python3
"""Native WHIR joint contraction study; holds qualified LogUp grinding fixed."""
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
SPEC = importlib.util.spec_from_file_location("grind_study", HERE.parent/"ziren-grind-study/run.py")
prior = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(prior)
ROOT, REV, NIGHTLY, BEFORE, AFTER = prior.ROOT, prior.REV, prior.NIGHTLY, prior.BEFORE, prior.AFTER
blob, require = prior.blob, prior.require
GRIND, GKR, PCS = prior.GRIND, prior.GKR, prior.PCS
STACKED = "crates/pcs/src/whir/stacked.rs"
SUMCHECK = "crates/pcs/src/whir/sumcheck.rs"
ANCHORS = {
    **prior.ANCHORS,
    SUMCHECK:"d7c05c4fe45c52a3126f32f1ad25ef604bc13369",
    "crates/pcs/src/whir/proof.rs":"f0ebee0f750bb8eb9162b74c0c26e838c91a73ce",
    "crates/pcs/src/config.rs":"a4ed5b717444fa11e67ddb20018356a0790f89da",
    "crates/pcs/src/whir/jagged.rs":"085c2e0553ad1b5b796ba977163709721f2256ca",
}
P3_REV, P3_ANCHORS = prior.P3_REV, prior.P3_ANCHORS
MODES = ("reference","tree","reuse","marginal","reference-aa")
STIR_MODES = ("reference","fft","rows","reference-aa")
ENCODING_MODES = ("reference","padded","planes","planes-padded","reference-aa")
ENCODING_P3_ANCHORS = {
    "dft/src/radix_2_dit_parallel.rs":"edc4e65a1643b9b73411c5551b483fcdaf2f2612",
}
STIR_P3_ANCHORS = {
    "commit/src/mmcs.rs":"f0061efab8a928fa03570e0e9427a6ba41e62e70",
    "matrix/src/lib.rs":"399adfefa0ea40c86338a9af634a6f57d3a4d89d",
    "dft/src/traits.rs":"a6409d6d6314f44e54125a47e4a399f947811875",
    "field/src/extension/quintic_extension.rs":"1200790de272a6a1c48fd8c6c5a3edb1f7ab399a",
}


def overlay(rel, data):
    if rel in (GRIND,GKR,PCS):
        return prior.overlay(rel,data)
    require(blob(data)==ANCHORS[rel],"source drift: "+rel)
    s=data.decode("utf-8")
    def rep(a,b):
        nonlocal s
        require(s.count(a)==1,"nonunique source marker: "+a[:100])
        s=s.replace(a,b,1)
    if rel==SUMCHECK:
        a="pub(crate) fn eq_table<EF: Field>(n: usize, point: &[EF]) -> Vec<EF> {\n"
        rep(a,'''pub(crate) fn eq_table<EF: Field>(n: usize, point: &[EF]) -> Vec<EF> {
    let mode=std::env::var("ZIREN_LAB_WHIR").unwrap_or_else(|_| "reference".into());
    if matches!(mode.as_str(),"tree"|"reuse"|"marginal"|"shadow") && n==point.len() {
        let mut v=Vec::with_capacity(1usize<<n);
        v.push(EF::ONE);
        use p3_maybe_rayon::prelude::*;
        for &z in point {
            let len=v.len();
            v.resize(2*len,EF::ZERO);
            let (lo,hi)=v.split_at_mut(len);
            if len >= 16384 {
                lo.par_iter_mut().zip(hi.par_iter_mut()).for_each(|(a,b)|{
                    let p=*a*z;
                    *b=p;
                    *a-=p;
                });
            } else {
                for (a,b) in lo.iter_mut().zip(hi) {
                    let p=*a*z;
                    *b=p;
                    *a-=p;
                }
            }
        }
        return v;
    }
''')
    elif rel==STACKED:
        a="        let open_times = open_timing::OpenTimes::new();\n"
        rep(a,'''        let lab_mode=std::env::var("ZIREN_LAB_WHIR").unwrap_or_else(|_| "reference".into());
        let mut lab_eq=None;
        let lab_enable_marginal=matches!(lab_mode.as_str(),"marginal"|"shadow")
            && engine.is_none() && self.config.starting_ood_samples==0
            && ff==self.config.round_parameters[0].folding_factor
            && stack_point.len()==lsh;
'''+a)
        a="        let _t_pevals = open_times.time(open_timing::Phase::StripeEvals);\n"
        rep(a,a+'''        let mut lab_marginal=if lab_enable_marginal {
            let rounds=prover_data.iter().map(|d|d.stripes.iter()
                .map(|s|s.guts().as_slice()).collect()).collect();
            LabMarginal::new(rounds,&stack_point,ff)
        } else {None};
        eprintln!("NATIVE_WHIR_PATH\\t{{\\"mode\\":\\"{}\\",\\"marginal\\":{},\\"lsh\\":{},\\"ff\\":{},\\"stripes\\":{}}}",
            lab_mode,lab_marginal.is_some(),lsh,ff,
            prover_data.iter().map(|d|d.stripes.len()).sum::<usize>());
''')
        a='''        let batch_evaluations: Vec<Vec<EF>> = if let Some(e) = engine.as_deref_mut() {
            e.stripe_evals(&stack_point)
        } else {
            let eq = eq_table(lsh, &stack_point);
            prover_data
                .iter()
                .map(|d| {
                    d.stripes.iter().map(|s| eq_weighted_sum(&eq, s.guts().as_slice())).collect()
                })
                .collect()
        };'''
        rep(a,'''        let batch_evaluations: Vec<Vec<EF>> = if let Some(e) = engine.as_deref_mut() {
            e.stripe_evals(&stack_point)
        } else if let Some(m)=lab_marginal.as_ref() {
            if lab_mode=="shadow" {
                let eq=eq_table(lsh,&stack_point);
                let reference:Vec<Vec<EF>>=prover_data.iter().map(|d|d.stripes.iter()
                    .map(|s|eq_weighted_sum(&eq,s.guts().as_slice())).collect()).collect();
                assert_eq!(m.evals,reference,"ordered stripe evaluations");
            }
            m.evals.clone()
        } else {
            let eq = eq_table(lsh, &stack_point);
            let values=prover_data
                .iter()
                .map(|d| {
                    d.stripes.iter().map(|s| eq_weighted_sum(&eq, s.guts().as_slice())).collect()
                })
                .collect();
            if lab_mode=="reuse" {lab_eq=Some(eq);}
            values
        };''')
        rep("        let virt: Vec<EF> = if engine.is_none() {",
            "        let virt: Vec<EF> = if engine.is_none() && lab_marginal.is_none() {")
        a="            let mut weight = eq_table(n, &stack_point);\n"
        rep(a,'''            if lab_marginal.is_some() {
                WhirFolder { f_vec:Vec::new(), weight:Vec::new(), claimed_sum }
            } else {
            let mut weight = lab_eq.take().unwrap_or_else(||eq_table(n, &stack_point));
''')
        rep("            WhirFolder { f_vec: virt, weight, claimed_sum }\n",
            "            WhirFolder { f_vec: virt, weight, claimed_sum }\n            }\n")
        rep("            let polys = if resident {\n",'''            let polys = if r==0 && lab_marginal.is_some() {
                let (materialized,polys)=lab_marginal.take().unwrap().fold(
                    lambda,folder.claimed_sum,&stack_point,&round_cfg.pow_bits,
                    challenger,&mut this_round_randomness,lab_mode=="shadow");
                folder=materialized;
                polys
            } else if resident {
''')
        s+="\n"+(HERE/"marginal_trial.rs").read_text()
    else:
        raise ValueError(rel)
    return s.encode("utf-8")


def run(args):
    encoding=args.study=="encoding"
    stir=args.study in ("stir","encoding")
    modes=ENCODING_MODES if encoding else STIR_MODES if stir else MODES
    if stir:
        import stir_overlay
    if encoding:
        import encoding_overlay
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
    dest=ROOT/"results/local"/("ziren-encoding-study" if encoding else "ziren-stir-study" if stir else "ziren-whir-study")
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
    if stir:
        edits=[(p,old,stir_overlay.extend(new,require) if str(p.relative_to(checkout))==STACKED else new)
               for p,old,new in edits]
    if encoding:
        edits=[(p,old,encoding_overlay.extend(new,require) if str(p.relative_to(checkout))==STACKED else new)
               for p,old,new in edits]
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
        p3_anchors={**P3_ANCHORS,**(STIR_P3_ANCHORS if stir else {}),**(ENCODING_P3_ANCHORS if encoding else {})}
        for p,sha in p3_anchors.items():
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
    summary={"schema":"native-encoding-study-v1" if encoding else "native-stir-study-v1" if stir else "native-whir-study-v1","upstream":REV,"plonky3":P3_REV,"geometry":"dynamic",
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
        if mode:
            child["ZIREN_LAB_GRIND"]="ordered-packed"
            if stir:
                child["ZIREN_LAB_WHIR"]="marginal"
                child["ZIREN_LAB_STIR"]="rows" if encoding else "reference" if mode=="reference-aa" else mode
                if encoding:
                    child["ZIREN_LAB_ENCODE"]="reference" if mode=="reference-aa" else mode
            else:
                child["ZIREN_LAB_WHIR"]="reference" if mode=="reference-aa" else mode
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
        paths=records(log,"NATIVE_WHIR_PATH")
        tests=records(log,"NATIVE_WHIR_SHADOW")
        stir_paths=records(log,"NATIVE_STIR_PATH")
        stir_folds=records(log,"NATIVE_STIR_FOLD")
        stir_tests=records(log,"NATIVE_STIR_SHADOW")
        fft_tests=records(log,"NATIVE_STIR_FFT_SHADOW")
        enc=records(log,"NATIVE_ENCODING")
        enc_tests=records(log,"NATIVE_ENCODE_SHADOW")
        initial=records(log,"NATIVE_INITIAL_COMMIT")
        if mode:
            g=[x for x in grinds if x["kind"]=="logup"]
            require(len(g)==1 and g[0]["mode"]=="ordered-packed" and g[0]["bits"]==22 and g[0]["pool_threads"]==args.threads,"missing/mismatched LogUp grind")
            require(any(x["kind"]=="whir" and x["bits"]==22 for x in grinds),"WHIR grinding not measured")
            require(sorted(x["phase"] for x in detail)==["gkr_build","gkr_extract","gkr_layers","pcs_reduce","pcs_whir"],"incomplete subphase timing")
            if stir:
                require(len(paths)==1 and paths[0]["mode"]=="marginal" and paths[0]["marginal"]
                        and paths[0]["lsh"]==21 and not tests,"matched marginal baseline not exercised")
                want="rows" if encoding or mode=="shadow" else "reference" if mode=="reference-aa" else mode
                require(len(stir_paths)==1 and stir_paths[0]["path"]==want
                        and stir_paths[0]["mode"]==("rows" if encoding else "reference" if mode=="reference-aa" else mode)
                        and len(stir_folds)==1,"STIR target path not exercised")
                sp=stir_paths[0]
                require(sp["cells"]==1<<(paths[0]["lsh"]-paths[0]["ff"])
                        and sp["terms"]>0 and sp["ff"]>0,"STIR geometry mismatch")
                if encoding:
                    want_enc="planes-padded" if mode=="shadow" else "reference" if mode=="reference-aa" else mode
                    want_mode="reference" if mode=="reference-aa" else mode
                    require(not stir_tests and not fft_tests,"unexpected STIR shadow")
                    require(len(enc)==2 and [x["round"] for x in enc]==[0,1]
                            and all(x["path"]==want_enc and x["mode"]==want_mode for x in enc),
                            "folded encoding path not exercised")
                    require(all(x["rows"]*x["columns"]==x["live_cells"]*5*(1<<x["rate"]) for x in enc),
                            "encoding geometry mismatch")
                    require(len(initial)>=2 and all(x["stripes"]>0 for x in initial),"missing initial commit diagnostics")
                    if mode=="shadow":
                        require(len(enc_tests)==len(enc) and all(t["checks"]==3 and t["rows"]==e["rows"]
                            and t["columns"]==e["columns"] for t,e in zip(enc_tests,enc)),
                            "encoding matrix shadow mismatch")
                    else:
                        require(not enc_tests,"unexpected encoding shadow")
                elif mode=="shadow":
                    require(len(stir_tests)==1 and len(fft_tests)==1
                            and stir_tests[0]["terms"]==sp["terms"]==fft_tests[0]["terms"]
                            and fft_tests[0]["cells"]==sp["cells"]
                            and stir_tests[0]["folds"]==sp["ff"]
                            and stir_tests[0]["folded_cells"]==sp["cells"]>>sp["ff"],
                            "STIR shadow mismatch")
                else:
                    require(not stir_tests and not fft_tests,"unexpected STIR shadow")
            else:
                require(len(paths)==1 and paths[0]["mode"]==("reference" if mode=="reference-aa" else mode)
                        and paths[0]["marginal"]==(mode in ("marginal","shadow"))
                        and paths[0]["lsh"]==21,"WHIR path not exercised")
                require((len(tests)==1 and tests[0]["folds"]==paths[0]["ff"]
                        and tests[0]["folded_cells"]==1<<(paths[0]["lsh"]-paths[0]["ff"]))
                        if mode=="shadow" else not tests,"shadow mismatch")
                require(not stir_paths and not stir_folds and not stir_tests and not fft_tests,
                        "unexpected STIR instrumentation")
        else:
            require(not grinds and not detail and not tests and not paths and not stir_paths
                    and not stir_folds and not stir_tests and not fft_tests and not enc and not enc_tests and not initial,"plain binary instrumented")
        rss=re.search(r"(?m)^\s*(\d+)\s+maximum resident set size\s*$",log)
        rss_kb=re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)",log)
        peak=int(rss[1]) if rss else int(rss_kb[1])*1024 if rss_kb else None
        row={"label":label,"mode":mode or "plain","prove":p,"verify":v,"peak_rss_bytes":peak,"grinds":grinds,"detail":detail,"selftest":tests,"whir_path":paths,
             "upstream_phase_log":[l for l in log.splitlines() if "shard phase done" in l or "whir opening" in l or ("shard phase" in l and "time.busy" in l)]}
        if stir:
            row.update(stir_path=stir_paths,stir_fold=stir_folds,stir_shadow=stir_tests,fft_shadow=fft_tests)
        if encoding:
            row.update(encoding=enc,encode_shadow=enc_tests,initial_commit=initial)
        else:
            require(not enc and not enc_tests and not initial,"unexpected encoding instrumentation")
        return row,vk
    for workload in args.workloads:
        plain_row,vk=sample(workload,None,"plain")
        oracle=(plain_row["prove"],vk)
        shadow,_=sample(workload,"shadow","shadow",oracle)
        row={"workload":workload,"plain":plain_row,"shadow":shadow,"samples":[]}
        for rep in range(args.repeats):
            order=modes[rep%len(modes):]+modes[:rep%len(modes)]
            # Independent processes, rotated order; no same-source timing is
            # inferred from plain vs instrumented. Preserve every sample.
            for mode in order:
                result,_=sample(workload,mode,f"r{rep}-{mode}",oracle)
                result["repeat"]=rep
                row["samples"].append(result)
        refs={x["repeat"]:x for x in row["samples"] if x["mode"]=="reference"}
        compare="padded" if encoding else "fft" if stir else "reuse"
        reuse={x["repeat"]:x for x in row["samples"] if x["mode"]==compare}
        row["medians"]={}
        for mode in modes:
            vals=[x for x in row["samples"] if x["mode"]==mode]
            def g(r): return next(x["us"] for x in r["detail"] if x["phase"]=="pcs_whir")
            row["medians"][mode]={"prove_us":statistics.median(x["prove"]["prove_us"] for x in vals),
                                  "whir_us":statistics.median(g(x) for x in vals),
                                  "paired_prove_ratio":statistics.median(x["prove"]["prove_us"]/refs[x["repeat"]]["prove"]["prove_us"] for x in vals),
                                  "paired_whir_ratio":statistics.median(g(x)/max(1,g(refs[x["repeat"]])) for x in vals),
                                  ("paired_whir_vs_padded" if encoding else "paired_whir_vs_fft" if stir else "paired_whir_vs_reuse"):statistics.median(g(x)/max(1,g(reuse[x["repeat"]])) for x in vals),
                                  "peak_rss_bytes":statistics.median(x["peak_rss_bytes"] for x in vals) if all(x["peak_rss_bytes"] is not None for x in vals) else None}
            if encoding:
                def enc_us(x): return sum(e["encode_us"] for e in x["encoding"])
                def hash_us(x): return sum(e["merkle_us"] for e in x["encoding"])
                row["medians"][mode].update(
                    encoding_us=statistics.median(enc_us(x) for x in vals),
                    merkle_us=statistics.median(hash_us(x) for x in vals),
                    paired_encoding_ratio=statistics.median(enc_us(x)/max(1,enc_us(refs[x["repeat"]])) for x in vals),
                    paired_encoding_vs_padded=statistics.median(enc_us(x)/max(1,enc_us(reuse[x["repeat"]])) for x in vals))
            elif stir:
                def kernel(x): return x["stir_path"][0]["us"]+x["stir_fold"][0]["us"]
                row["medians"][mode].update(
                    first_absorb_us=statistics.median(x["stir_path"][0]["us"] for x in vals),
                    following_fold_us=statistics.median(x["stir_fold"][0]["us"] for x in vals),
                    paired_kernel_ratio=statistics.median(kernel(x)/max(1,kernel(refs[x["repeat"]])) for x in vals),
                    paired_kernel_vs_fft=statistics.median(kernel(x)/max(1,kernel(reuse[x["repeat"]])) for x in vals))
        summary["workloads"].append(row)
        (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    clean()
    if encoding:
        compact={"schema":summary["schema"],"threads":args.threads,"workloads":[{
            "workload":w["workload"],"medians":w["medians"],
            "encoding":{m:next(s["encoding"] for s in w["samples"] if s["mode"]==m) for m in modes},
            "initial_commit":next(s["initial_commit"] for s in w["samples"] if s["mode"]=="reference"),
            "shadow":w["shadow"]["encode_shadow"],
            "all_proof_bytes_match":True} for w in summary["workloads"]]}
    elif stir:
        compact={"schema":summary["schema"],"threads":args.threads,"workloads":[{
            "workload":w["workload"],"medians":w["medians"],
            "paths":{m:next(s["stir_path"] for s in w["samples"] if s["mode"]==m) for m in modes},
            "shadow":w["shadow"]["stir_shadow"],"fft_shadow":w["shadow"]["fft_shadow"],
            "whir_logs":{m:next([l for l in s["upstream_phase_log"] if "whir opening" in l]
                for s in w["samples"] if s["mode"]==m) for m in modes},
            "all_proof_bytes_match":True} for w in summary["workloads"]]}
    else:
        compact={"schema":summary["schema"],"threads":args.threads,"workloads":[{"workload":w["workload"],"medians":w["medians"],"reference_detail":next(s["detail"] for s in w["samples"] if s["mode"]=="reference"),"reference_whir_log":next(s["upstream_phase_log"] for s in w["samples"] if s["mode"]=="reference"),"marginal_whir_log":next(s["upstream_phase_log"] for s in w["samples"] if s["mode"]=="marginal"),"path":next(s["whir_path"] for s in w["samples"] if s["mode"]=="marginal"),"selftest":w["shadow"]["selftest"],"all_proof_bytes_match":True} for w in summary["workloads"]]}
    print(json.dumps(compact,indent=2))
    print("Complete local report:",out/"summary.json")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study",choices=["whir","stir","encoding"],default="whir")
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
