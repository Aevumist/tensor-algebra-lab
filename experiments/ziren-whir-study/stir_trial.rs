// Exact post-commit STIR trial. Scope: first STIR absorption and the
// following fold batch. The original dense folder resumes after that batch.
// Source: finite-fourier-lab/experiments/stir-transpose/codeword.md.
// No change to queries, transcript, commitment, opening or proof format.

fn lab_stir_fft_add<F, EF, D>(
    weight: &mut [EF], indices: &[usize], coeffs: &[EF], domain_log: usize,
    generator: EF, dft: &D,
) -> bool
where
    F: TwoAdicField, EF: ExtensionField<F> + TwoAdicField,
    D: TwoAdicSubgroupDft<F>,
{
    if domain_log > F::TWO_ADICITY || domain_log > 20
        || indices.len() != coeffs.len() || domain_log >= usize::BITS as usize
    { return false; }
    let domain=1usize<<domain_log;
    if weight.len()>domain || indices.iter().any(|&i|i>=domain)
        || generator!=EF::from(F::two_adic_generator(domain_log))
    {return false;}
    // Transposed multipoint evaluation: output i is sum_j c_j*g^(idx_j*i).
    // Duplicate indices are merged internally only; every transcript
    // occurrence has already been processed in monomial_coeffs.
    let width=EF::DIMENSION;
    let mut spectrum=alloc::vec![F::ZERO;domain*width];
    for (&idx,c) in indices.iter().zip(coeffs) {
        for (a,&b) in spectrum[idx*width..(idx+1)*width].iter_mut()
            .zip(c.as_basis_coefficients_slice()) {*a+=b;}
    }
    let matrix=dft.dft_batch(RowMajorMatrix::new(spectrum,width)).to_row_major_matrix();
    assert_eq!(matrix.height(),domain);
    assert_eq!(matrix.width(),width);
    use p3_maybe_rayon::prelude::*;
    let used=weight.len()*width;
    weight.par_iter_mut().zip(matrix.values[..used].par_chunks_exact(width))
        .for_each(|(w,row)|*w+=EF::from_basis_coefficients_slice(row).unwrap());
    true
}

struct LabStirTerm<F,EF> {
    idx:usize,
    root:F,
    coeff:EF,
    lanes:Vec<EF>,
}
struct LabStirRows<F,EF> {
    terms:Vec<LabStirTerm<F,EF>>,
    old_log:usize,
    ff:usize,
    oracle:Option<(Vec<Vec<EF>>,Vec<EF>)>,
}

impl<F,EF> LabStirRows<F,EF>
where F:TwoAdicField, EF:ExtensionField<F>+TwoAdicField {
    fn new(
        matrix:&RowMajorMatrix<F>, old_log:usize, row_log:usize, ff:usize,
        n:usize, generator:EF, indices:&[usize], coeffs:&[EF],
        points:&[Vec<EF>], shadow:bool,
    )->Option<Self> {
        if ff==0 || ff>8 || old_log<ff || old_log>F::TWO_ADICITY
            || row_log>F::TWO_ADICITY || row_log>EF::TWO_ADICITY
            || old_log>=usize::BITS as usize
            || row_log>=usize::BITS as usize || row_log<old_log-ff
            || indices.len()!=coeffs.len() || points.len()!=coeffs.len()
        {return None;}
        let domain=1usize<<old_log;
        let rows=1usize<<row_log;
        let width=1usize<<ff;
        let g=F::two_adic_generator(old_log);
        let row_g=F::two_adic_generator(row_log);
        if generator!=EF::from(g) || EF::two_adic_generator(row_log)!=EF::from(row_g)
            || !n.is_power_of_two() || n>domain || n%width!=0 || n/width>rows
            || matrix.height()!=rows || matrix.width()!=width*EF::DIMENSION
            || row_g.exp_power_of_2(row_log-(old_log-ff))!=g.exp_power_of_2(ff)
            || indices.iter().any(|&i|i>=domain)
        {return None;}
        let mut terms=Vec::with_capacity(indices.len());
        for ((&idx,&coeff),point) in indices.iter().zip(coeffs).zip(points) {
            let root=g.exp_u64(idx as u64);
            if *point!=map_to_pow_lsb(EF::from(root),n.trailing_zeros() as usize) {
                return None;
            }
            let row_idx=(idx % (1usize<<(old_log-ff))) << (row_log-(old_log-ff));
            assert_eq!(row_g.exp_u64(row_idx as u64),root.exp_power_of_2(ff));
            let row=matrix.row_slice(row_idx)?;
            let lanes=row.chunks_exact(EF::DIMENSION)
                .map(|v|EF::from_basis_coefficients_slice(v).unwrap()).collect();
            terms.push(LabStirTerm{idx,root,coeff,lanes});
        }
        Some(Self{terms,old_log,ff,oracle:shadow.then(||(points.to_vec(),coeffs.to_vec()))})
    }

    fn fold<Ch,D>(
        mut self, folder:&mut WhirFolder<EF>, pow_bits:&[usize],
        challenger:&mut Ch, randomness:&mut Vec<EF>, dft:&D,
    )->Vec<(SumcheckPoly<EF>,ProofOfWork<F>)>
    where Ch:FieldChallenger<F>+GrindingChallenger<Witness=F>+Clone+Sync+'static,
          D:TwoAdicSubgroupDft<F>,
    {
        assert!(randomness.is_empty());
        assert_eq!(folder.f_vec.len(),folder.weight.len());
        assert!(folder.f_vec.len().is_power_of_two() && folder.f_vec.len() >= 1usize<<self.ff);
        assert!(self.terms.iter().all(|t|t.lanes.len()==1usize<<self.ff));
        let oracle=self.oracle.take().map(|(p,c)|{
            let mut f=WhirFolder{f_vec:folder.f_vec.clone(),weight:folder.weight.clone(),
                claimed_sum:folder.claimed_sum};
            f.absorb_monomial_tables(&p,&c);
            (f,challenger.clone())
        });
        let mut polys=Vec::with_capacity(self.ff);
        for round in 0..self.ff {
            let half=folder.f_vec.len()/2;
            let mut c0=EF::ZERO;
            let mut c2=EF::ZERO;
            // Keep the same dense OOD/initial-weight kernel as the original.
            for i in 0..half {
                let (flo,fhi)=(folder.f_vec[2*i],folder.f_vec[2*i+1]);
                let (wlo,whi)=(folder.weight[2*i],folder.weight[2*i+1]);
                c0+=wlo*flo;
                c2+=(fhi-flo)*(whi-wlo);
            }
            // E_v is the immutable committed polynomial evaluated on
            // the selected row. Pair its columns as the real fold advances.
            for term in &self.terms {
                let mut power=F::ONE;
                let root2=term.root*term.root;
                let mut s0=EF::ZERO;
                let mut s2=EF::ZERO;
                for pair in term.lanes.chunks_exact(2) {
                    s0+=pair[0]*power;
                    s2+=(pair[1]-pair[0])*power;
                    power*=root2;
                }
                c0+=term.coeff*s0;
                c2+=term.coeff*(term.root-F::ONE)*s2;
            }
            let c1=folder.claimed_sum-c0.double()-c2;
            challenger.observe_algebra_element(c0);
            challenger.observe_algebra_element(c1);
            challenger.observe_algebra_element(c2);
            let pow=crate::whir::grind::accelerated_grind(
                challenger,pow_bits.get(round).copied().unwrap_or(0));
            let rc:EF=challenger.sample_algebra_element();
            folder.claimed_sum=c0+c1*rc+c2*rc*rc;
            for i in 0..half {
                folder.f_vec[i]=folder.f_vec[2*i]+rc*(folder.f_vec[2*i+1]-folder.f_vec[2*i]);
                folder.weight[i]=folder.weight[2*i]+rc*(folder.weight[2*i+1]-folder.weight[2*i]);
            }
            folder.f_vec.truncate(half);
            folder.weight.truncate(half);
            for term in &mut self.terms {
                term.coeff*=EF::ONE-rc+rc*term.root;
                term.root*=term.root;
                let half=term.lanes.len()/2;
                for i in 0..half {
                    term.lanes[i]=term.lanes[2*i]+rc*(term.lanes[2*i+1]-term.lanes[2*i]);
                }
                term.lanes.truncate(half);
            }
            polys.push((SumcheckPoly(alloc::vec![c0,c1,c2]),ProofOfWork(pow)));
            randomness.push(rc);
        }
        // One batch only. Materialize the *small* remaining symbolic
        // weight so that every later round uses the original dense path.
        let log=self.old_log-self.ff;
        let domain=1usize<<log;
        let g=F::two_adic_generator(log);
        let indices:Vec<usize>=self.terms.iter().map(|t|t.idx%domain).collect();
        let coeffs:Vec<EF>=self.terms.iter().map(|t|t.coeff).collect();
        assert!(self.terms.iter().zip(&indices).all(|(t,&i)|t.root==g.exp_u64(i as u64)));
        let fft=lab_stir_fft_add::<F,EF,D>(&mut folder.weight,&indices,&coeffs,log,EF::from(g),dft);
        if !fft {
            // Exact fallback, no partial FFT write on false.
            for term in &self.terms {
                let mut power=F::ONE;
                for w in &mut folder.weight {
                    *w+=term.coeff*power;
                    power*=term.root;
                }
            }
        }
        if let Some((mut expected,mut ch))=oracle {
            let mut rc=Vec::new();
            let ref_polys=expected.fold_variables::<F,_>(self.ff,pow_bits,&mut ch,&mut rc);
            assert_eq!(*randomness,rc,"STIR fold challenges");
            assert_eq!(polys.len(),ref_polys.len());
            for ((a,ap),(b,bp)) in polys.iter().zip(ref_polys) {
                assert_eq!(a.0,b.0,"STIR fold coefficients");
                assert_eq!(ap.0,bp.0,"STIR grinding witness");
            }
            assert_eq!(folder.claimed_sum,expected.claimed_sum,"STIR folded claim");
            assert_eq!(folder.f_vec,expected.f_vec,"STIR folded polynomial");
            assert_eq!(folder.weight,expected.weight,"STIR folded weight");
            eprintln!("NATIVE_STIR_SHADOW\t{{\"folds\":{},\"terms\":{},\"folded_cells\":{}}}",
                      self.ff,self.terms.len(),folder.f_vec.len());
        }
        polys
    }
}
