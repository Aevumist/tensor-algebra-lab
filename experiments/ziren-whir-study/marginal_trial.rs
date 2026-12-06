// Appended only to pinned whir/stacked.rs in the native trial.
// Exact first-batch tensor marginal; see finite-fourier-lab's public
// whir-marginal experiment (source 56e2bdce). No protocol changes.
// No value-dependent support pruning; original immutable stripes are retained.

struct LabMarginal<'a, F: p3_field::Field, EF: ExtensionField<F>> {
    rounds: Vec<Vec<&'a [F]>>,
    high: Vec<EF>,
    low: Vec<EF>,
    marginals: Vec<Vec<EF>>,
    evals: Vec<Vec<EF>>,
    ff: usize,
}

impl<'a, F: p3_field::Field, EF: ExtensionField<F>> LabMarginal<'a, F, EF> {
    fn new(rounds: Vec<Vec<&'a [F]>>, point: &[EF], ff: usize) -> Option<Self> {
        if ff == 0 || ff > 6 || point.len() < ff || point.len() >= usize::BITS as usize
            || rounds.is_empty() || rounds.iter().any(|r| r.is_empty())
        { return None; }
        let n=1usize << point.len();
        if rounds.iter().flatten().any(|s| s.len()!=n) {return None;}
        let width=1usize << ff;
        let high=eq_table(point.len()-ff,&point[ff..]);
        let low=eq_table(ff,&point[..ff]);
        let mut marginals=Vec::new();
        let mut evals=Vec::new();
        use p3_maybe_rayon::prelude::*;
        const TILE:usize=4096;
        for round in &rounds {
            let mut e=Vec::with_capacity(round.len());
            for stripe in round {
                // One independent partial vector per tile, merged in EF.
                let m=stripe.par_chunks(width*TILE).zip(high.par_chunks(TILE))
                    .map(|(values,weights)|{
                        let mut m=alloc::vec![EF::ZERO;width];
                        for (row,&h) in values.chunks_exact(width).zip(weights) {
                            for (a,&v) in m.iter_mut().zip(row) {*a+=h*v;}
                        }
                        m
                    }).reduce(||alloc::vec![EF::ZERO;width],|mut a,b|{
                        for (x,y) in a.iter_mut().zip(b) {*x+=y;}
                        a
                    });
                e.push(m.iter().zip(&low).fold(EF::ZERO,|s,(&a,&b)|s+a*b));
                marginals.push(m);
            }
            evals.push(e);
        }
        Some(Self { rounds,high,low,marginals,evals,ff })
    }

    fn weighted_stripes(&self,lambda:EF)->Vec<(&'a [F],EF)> {
        let mut lam=EF::ONE;
        self.rounds.iter().flatten().map(|&stripe|{
            let pair=(stripe,lam);
            lam*=lambda;
            pair
        }).collect()
    }

    fn fold<Ch>(
        self, lambda:EF, claim:EF, point:&[EF], pow_bits:&[usize],
        challenger:&mut Ch, randomness:&mut Vec<EF>, shadow:bool,
    )->(WhirFolder<EF>,Vec<(SumcheckPoly<EF>,ProofOfWork<F>)>)
    where Ch:FieldChallenger<F>+GrindingChallenger<Witness=F>+Clone+Sync+'static,
    {
        let width=1usize<<self.ff;
        let weighted=self.weighted_stripes(lambda);
        assert_eq!(weighted.len(),self.marginals.len());
        let mut q=alloc::vec![EF::ZERO;width];
        for ((_,lam),m) in weighted.iter().zip(&self.marginals) {
            for (a,&x) in q.iter_mut().zip(m) {*a+=*lam*x;}
        }
        // Run the original transcript-bearing fold on the contracted
        // width-2^ff polynomial. No future challenges are predicted.
        let mut tiny=WhirFolder{f_vec:q,weight:self.low,claimed_sum:claim};
        let mut oracle_ch=shadow.then(||challenger.clone());
        assert!(randomness.is_empty());
        let polys=tiny.fold_variables::<F,_>(self.ff,pow_bits,challenger,randomness);
        assert_eq!(tiny.f_vec.len(),1);
        assert_eq!(tiny.weight.len(),1);
        assert_eq!(randomness.len(),self.ff);
        let t=eq_table(self.ff,randomness);
        let coefficients:Vec<Vec<EF>>=weighted.iter().map(|(_,lam)|
            t.iter().map(|&v|*lam*v).collect()
        ).collect();

        // Materialize the folded coefficients directly, once all first
        // batch challenges have been observed, in the original order.
        use p3_maybe_rayon::prelude::*;
        const TILE:usize=4096;
        let mut f=alloc::vec![EF::ZERO;self.high.len()];
        f.par_chunks_mut(TILE).enumerate().for_each(|(tile,out)|{
            let base=tile*TILE*width;
            for ((stripe,_),c) in weighted.iter().zip(&coefficients) {
                let rows=&stripe[base..base+out.len()*width];
                for (a,row) in out.iter_mut().zip(rows.chunks_exact(width)) {
                    for (&v,&w) in row.iter().zip(c) {*a+=w*v;}
                }
            }
        });
        let mut w=self.high;
        let low=tiny.weight[0];
        w.par_iter_mut().for_each(|x|*x*=low);

        if let Some(ch)=oracle_ch.as_mut() {
            // Same real initial challenge, full ordinary polynomial and
            // weight. The oracle is excluded from timing samples.
            let dense=lambda_combination(&weighted,1usize<<point.len());
            let mut ref_folder=WhirFolder{
                f_vec:dense,weight:eq_table(point.len(),point),claimed_sum:claim,
            };
            let mut ref_r=Vec::new();
            let ref_polys=ref_folder.fold_variables::<F,_>(
                self.ff,pow_bits,ch,&mut ref_r
            );
            assert_eq!(*randomness,ref_r,"first-batch challenges");
            assert_eq!(polys.len(),ref_polys.len());
            for ((a,ap),(b,bp)) in polys.iter().zip(ref_polys) {
                assert_eq!(a.0,b.0,"first-batch coefficients");
                assert_eq!(ap.0,bp.0,"first-batch grinding witness");
            }
            assert_eq!(tiny.claimed_sum,ref_folder.claimed_sum,"first-batch claim");
            assert_eq!(f,ref_folder.f_vec,"first-batch folded polynomial");
            assert_eq!(w,ref_folder.weight,"first-batch folded weight");
            eprintln!("NATIVE_WHIR_SHADOW\t{{\"folds\":{},\"folded_cells\":{},\"stripe_count\":{}}}",
                      self.ff,f.len(),weighted.len());
        }
        (WhirFolder{f_vec:f,weight:w,claimed_sum:tiny.claimed_sum},polys)
    }
}
