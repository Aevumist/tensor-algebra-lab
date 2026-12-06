"""Append the exact first-post-commit STIR trial to the existing WHIR overlay."""
from pathlib import Path

def extend(data, require):
    s=data.decode("utf-8")
    def rep(a,b):
        nonlocal s
        require(s.count(a)==1,"nonunique STIR marker: "+a[:100])
        s=s.replace(a,b,1)
    a="        let mut lab_eq=None;\n"
    rep(a,a+'''        let lab_stir_mode=std::env::var("ZIREN_LAB_STIR").unwrap_or_else(|_|"off".into());
        let mut lab_stir_pending:Option<LabStirRows<F,EF>>=None;
''')
    a="            let polys = if r==0 && lab_marginal.is_some() {\n"
    rep(a,'''            let lab_stir_fold_start=(r==1 && lab_stir_mode!="off").then(std::time::Instant::now);
            let polys = if r==1 && lab_stir_pending.is_some() {
                let pending=lab_stir_pending.take().unwrap();
                assert_eq!(pending.ff,round_cfg.folding_factor);
                pending.fold(&mut folder,&round_cfg.pow_bits,challenger,
                    &mut this_round_randomness,self.dft.as_ref())
            } else if r==0 && lab_marginal.is_some() {
''')
    a="            round_sumcheck_polys.push(polys.iter().map(|(p, _)| p.clone()).collect());\n"
    rep(a,'''            if let Some(start)=lab_stir_fold_start {
                eprintln!("NATIVE_STIR_FOLD\\t{{\\"us\\":{}}}",start.elapsed().as_micros());
            }
'''+a)
    a="                folder.absorb_monomial_tables(&stir_points, &mono_coeffs);\n"
    rep(a,'''                if r==0 && lab_stir_mode!="off" {
                    let start=std::time::Instant::now();
                    let shadow=lab_stir_mode=="shadow";
                    // Direct full-weight FFT check under the real transcript,
                    // outside timed runs. No proof challenger is changed.
                    if shadow {
                        let mut expected=WhirFolder{f_vec:Vec::new(),weight:folder.weight.clone(),
                            claimed_sum:folder.claimed_sum};
                        expected.absorb_monomial_tables(&stir_points,&mono_coeffs);
                        let mut fft=folder.weight.clone();
                        assert!(lab_stir_fft_add::<F,EF,D>(&mut fft,&indices,&mono_coeffs,
                            prev_domain_log,g_prev,self.dft.as_ref()));
                        assert_eq!(fft,expected.weight,"first STIR FFT weight");
                        eprintln!("NATIVE_STIR_FFT_SHADOW\\t{{\\"cells\\":{},\\"terms\\":{}}}",
                            fft.len(),indices.len());
                    }
                    let rows=if matches!(lab_stir_mode.as_str(),"rows"|"shadow") && engine.is_none() {
                        match &this_tree {
                            PrevTree::Host(data)=>{
                                let matrices=self.mmcs.get_matrices(data);
                                if matrices.len()==1 {
                                    LabStirRows::new(matrices[0],prev_domain_log,this_domain_log,
                                        next_ff,folder.f_vec.len(),g_prev,&indices,&mono_coeffs,
                                        &stir_points,shadow)
                                } else {None}
                            }
                            _=>None,
                        }
                    } else {None};
                    let path=if let Some(rows)=rows {
                        assert!(lab_stir_pending.is_none());
                        lab_stir_pending=Some(rows);
                        "rows"
                    } else if matches!(lab_stir_mode.as_str(),"fft"|"rows"|"shadow")
                        && engine.is_none()
                        && lab_stir_fft_add::<F,EF,D>(&mut folder.weight,&indices,&mono_coeffs,
                            prev_domain_log,g_prev,self.dft.as_ref())
                    { "fft" } else {
                        folder.absorb_monomial_tables(&stir_points,&mono_coeffs);
                        "reference"
                    };
                    eprintln!("NATIVE_STIR_PATH\\t{{\\"mode\\":\\"{}\\",\\"path\\":\\"{}\\",\\"terms\\":{},\\"cells\\":{},\\"old_log\\":{},\\"row_log\\":{},\\"ff\\":{},\\"us\\":{}}}",
                        lab_stir_mode,path,indices.len(),folder.f_vec.len(),prev_domain_log,
                        this_domain_log,next_ff,start.elapsed().as_micros());
                } else {
                    folder.absorb_monomial_tables(&stir_points,&mono_coeffs);
                }
''')
    a="        let _t_final = open_times.time(open_timing::Phase::FinalRound);\n"
    rep(a,"        assert!(lab_stir_pending.is_none(),\"unconsumed symbolic STIR state\");\n"+a)
    s+="\n"+(Path(__file__).resolve().parent/"stir_trial.rs").read_text()
    return s.encode("utf-8")
