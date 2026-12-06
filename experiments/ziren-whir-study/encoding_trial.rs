// Native folded-codeword controls: no changes to commitment or verifier.
// The rate padding is structural, not inferred from witness values.
fn lab_folded_encode<F, EF, D, EFDft>(
    values:&[EF], width:usize, rate:usize, dft:&D, ef_dft:&EFDft, mode:&str,
)->(RowMajorMatrix<F>, &'static str)
where
    F: TwoAdicField,
    EF: ExtensionField<F> + TwoAdicField,
    D: TwoAdicSubgroupDft<F>,
    EFDft: TwoAdicSubgroupDft<EF>,
{
    assert!(width.is_power_of_two() && values.len().is_power_of_two());
    assert!(values.len()>=width && values.len()%width==0);
    let padded_len=values.len().checked_mul(1usize.checked_shl(rate as u32).unwrap()).unwrap();
    let log=(padded_len/width).trailing_zeros() as usize;
    assert!(log<=EF::TWO_ADICITY);
    let base_eligible=log<=F::TWO_ADICITY && EF::two_adic_generator(log)==EF::from(F::two_adic_generator(log));
    if matches!(mode,"planes"|"planes-padded") && base_eligible {
        // Coefficient coordinates are contiguous: the original output
        // flattening has exactly this same row/column order. The root lies
        // in the base field, so each coordinate transforms independently.
        let base_width=width*EF::DIMENSION;
        let mut flat=Vec::with_capacity(padded_len*EF::DIMENSION);
        for v in values {flat.extend_from_slice(v.as_basis_coefficients_slice());}
        flat.resize(padded_len*EF::DIMENSION,F::ZERO);
        let input=RowMajorMatrix::new(flat,base_width);
        let out=if mode=="planes-padded" {
            dft.dft_batch_padded(input,rate).to_row_major_matrix()
        } else {
            dft.dft_batch(input).to_row_major_matrix()
        };
        return (out,if mode=="planes-padded" {"planes-padded"} else {"planes"});
    }
    let mut padded=values.to_vec();
    padded.resize(padded_len,EF::ZERO);
    let input=RowMajorMatrix::new(padded,width);
    let (out,path)=if mode=="padded" {
        (ef_dft.dft_batch_padded(input,rate).to_row_major_matrix(),"padded")
    } else {
        (ef_dft.dft_batch(input).to_row_major_matrix(),"reference")
    };
    let flat=out.values.iter().flat_map(|v|v.as_basis_coefficients_slice().iter().copied()).collect();
    (RowMajorMatrix::new(flat,width*EF::DIMENSION),path)
}

fn lab_qualify_folded_encode<F,EF,D,EFDft>(
    values:&[EF],width:usize,rate:usize,dft:&D,ef_dft:&EFDft,mode:&str,
)->(RowMajorMatrix<F>, &'static str)
where
    F:TwoAdicField, EF:ExtensionField<F>+TwoAdicField,
    D:TwoAdicSubgroupDft<F>, EFDft:TwoAdicSubgroupDft<EF>,
{
    if mode!="shadow" {
        return lab_folded_encode(values,width,rate,dft,ef_dft,mode);
    }
    let (reference,_)=lab_folded_encode(values,width,rate,dft,ef_dft,"reference");
    let mut selected=None;
    for candidate in ["padded","planes","planes-padded"] {
        let (out,path)=lab_folded_encode(values,width,rate,dft,ef_dft,candidate);
        assert_eq!(path,candidate,"unsupported encoding path");
        assert_eq!(reference.width(),out.width());
        assert_eq!(reference.height(),out.height());
        assert_eq!(reference.values,out.values,"full encoded matrix mismatch");
        if candidate=="planes-padded" {selected=Some(out);}
    }
    eprintln!("NATIVE_ENCODE_SHADOW\t{{\"rows\":{},\"columns\":{},\"checks\":3}}",reference.height(),reference.width());
    (selected.expect("qualified candidate"),"planes-padded")
}
