"""Extend the qualified STIR overlay with isolated encoding controls."""
from pathlib import Path

def extend(data, require):
    s=data.decode("utf-8")
    def rep(a,b):
        nonlocal s
        require(s.count(a)==1,"nonunique encoding marker: "+a[:80])
        s=s.replace(a,b,1)
    a='''        let mats: Vec<RowMajorMatrix<F>> = stripes.iter().map(|s| self.encode_stripe(s)).collect();
        let (commitment, prover_data) = self.mmcs.commit(mats);
'''
    rep(a,'''        let lab_initial_start=std::time::Instant::now();
        let mats: Vec<RowMajorMatrix<F>> = stripes.iter().map(|s| self.encode_stripe(s)).collect();
        let lab_initial_encode_us=lab_initial_start.elapsed().as_micros();
        let lab_initial_hash_start=std::time::Instant::now();
        let (commitment, prover_data) = self.mmcs.commit(mats);
        eprintln!("NATIVE_INITIAL_COMMIT\\t{{\\"stripes\\":{},\\"encode_us\\":{},\\"merkle_us\\":{}}}",
            stripes.len(),lab_initial_encode_us,lab_initial_hash_start.elapsed().as_micros());
''')
    a='''                    let width = 1usize << next_ff;
                    let mut padded = folder.f_vec.clone();
                    padded.resize(padded.len() << round_cfg.log_inv_rate, EF::ZERO);
                    let ef_mat =
                        ef_dft.dft_batch(RowMajorMatrix::new(padded, width)).to_row_major_matrix();
                    let base_vals: Vec<F> = ef_mat
                        .values
                        .iter()
                        .flat_map(|e| e.as_basis_coefficients_slice().iter().copied())
                        .collect();
                    let leaves = RowMajorMatrix::new(base_vals, width * EF::DIMENSION);
                    let (commitment, this_data) = self.mmcs.commit(alloc::vec![leaves]);
'''
    rep(a,'''                    let width = 1usize << next_ff;
                    let lab_encode_mode=std::env::var("ZIREN_LAB_ENCODE").unwrap_or_else(|_|"reference".into());
                    let lab_encode_start=std::time::Instant::now();
                    let (leaves,lab_path)=lab_qualify_folded_encode(
                        &folder.f_vec,width,round_cfg.log_inv_rate,self.dft.as_ref(),ef_dft.as_ref(),&lab_encode_mode);
                    let lab_encode_us=lab_encode_start.elapsed().as_micros();
                    let lab_rows=leaves.height();
                    let lab_cols=leaves.width();
                    let lab_merkle_start=std::time::Instant::now();
                    let (commitment, this_data) = self.mmcs.commit(alloc::vec![leaves]);
                    eprintln!("NATIVE_ENCODING\\t{{\\"round\\":{},\\"mode\\":\\"{}\\",\\"path\\":\\"{}\\",\\"rows\\":{},\\"columns\\":{},\\"live_cells\\":{},\\"rate\\":{},\\"encode_us\\":{},\\"merkle_us\\":{}}}",
                        r,lab_encode_mode,lab_path,lab_rows,lab_cols,folder.f_vec.len(),round_cfg.log_inv_rate,
                        lab_encode_us,lab_merkle_start.elapsed().as_micros());
''')
    s+="\n"+(Path(__file__).resolve().parent/"encoding_trial.rs").read_text()
    return s.encode("utf-8")
