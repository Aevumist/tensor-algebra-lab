// Research-only, appended to the exact pinned Ziren whir/grind.rs.
// All variants search the same canonical witness range, preserve the
// smallest passing witness, and mutate the transcript using its original
// scalar check_witness. No query, hash, difficulty or verifier change.

use p3_field::{Field as LabField, PackedValue as LabPackedValue, PrimeCharacteristicRing as LabRing, PrimeField64 as LabPrime};
use p3_maybe_rayon::search::find_map_first as lab_find_first;
use p3_symmetric::Permutation as LabPermutation;
use crate::jagged_pcs::{JaggedVal as LabVal, JaggedChallenger as LabChallenger};

type LabPacked = <LabVal as LabField>::Packing;

fn lab_prefix(c: &LabChallenger) -> ([LabVal; 16], usize) {
    let i = c.input_buffer.len();
    assert!(i < 8);
    let mut s = c.sponge_state;
    s[..8].fill(LabVal::ZERO);
    s[..i].copy_from_slice(&c.input_buffer);
    s[8] += LabVal::from_u8((i + 1) as u8);
    (s, i)
}

fn lab_search(c: &LabChallenger, bits: usize, mode: &str) -> LabVal {
    assert!(bits < 64 && (1u64 << bits) < LabVal::ORDER_U64);
    if bits == 0 { return LabVal::ZERO; }
    let mask = (1u64 << bits) - 1;
    let order = LabVal::ORDER_U64;
    match mode {
        "ordered-clone" => lab_find_first(0..order, || (), |(), i| {
            let w = LabVal::from_u64(i);
            let mut probe = c.clone();
            probe.check_witness(bits, w).then_some(w)
        }),
        "ordered-scalar" => {
            let (prefix, slot) = lab_prefix(c);
            lab_find_first(0..order, || (), |(), i| {
                let w = LabVal::from_u64(i);
                let mut s = prefix;
                s[slot] = w;
                c.permutation.permute_mut(&mut s);
                ((s[7].as_canonical_u64() & mask) == 0).then_some(w)
            })
        }
        "ordered-packed" => {
            let (prefix, slot) = lab_prefix(c);
            let prefix = prefix.map(LabPacked::from);
            let lanes = LabPacked::WIDTH as u64;
            lab_find_first(0..order.div_ceil(lanes), || (), |(), batch| {
                let base = batch * lanes;
                let mut s = prefix;
                s[slot] = LabPacked::from_fn(|lane| {
                    let i = base + lane as u64;
                    // Canonical tail lanes are masked below, never returned.
                    LabVal::from_u64(i.min(order - 1))
                });
                c.permutation.permute_mut(&mut s);
                s[7].as_slice().iter().enumerate().find_map(|(lane, y)| {
                    let i = base + lane as u64;
                    (i < order && (y.as_canonical_u64() & mask) == 0)
                        .then(|| LabVal::from_u64(i))
                })
            })
        }
        _ => panic!("unknown grind trial mode"),
    }.expect("no canonical passing witness")
}

fn lab_apply(c: &mut LabChallenger, bits: usize, mode: &str) -> LabVal {
    let w = lab_search(c, bits, mode);
    assert!(c.check_witness(bits, w), "candidate failed original scalar check");
    w
}

fn lab_same_state(a: &LabChallenger, b: &LabChallenger) {
    assert_eq!(a.sponge_state, b.sponge_state, "sponge state");
    assert_eq!(a.input_buffer, b.input_buffer, "input buffer");
    assert_eq!(a.output_buffer, b.output_buffer, "output buffer");
}

// Low-cost independent scalar ascending oracle on all rate-buffer
// positions and post-squeeze states. Does not touch the proof challenger.
fn lab_selftest() {
    use p3_challenger::{CanObserve, CanSample};
    let mut count = 0;
    for seed in 0..4u64 {
        for pending in 0..8usize {
            let mut c = LabChallenger::new(crate::inner_perm());
            for i in 0..(16 + pending) {
                c.observe(LabVal::from_u64(seed*131 + (i as u64)*17 + 1));
            }
            for squeeze in [false, true] {
                let mut base = c.clone();
                if squeeze {
                    let _: LabVal = base.sample();
                }
                for bits in [0, 1, 4, 8, 12] {
                    let expected = if bits == 0 { LabVal::ZERO } else {
                        (0..LabVal::ORDER_U64).find_map(|i| {
                            let w = LabVal::from_u64(i);
                            let mut q = base.clone();
                            q.check_witness(bits,w).then_some(w)
                        }).expect("oracle witness")
                    };
                    let mut oracle = base.clone();
                    assert!(oracle.check_witness(bits,expected));
                    for mode in ["ordered-clone","ordered-scalar","ordered-packed"] {
                        let mut trial = base.clone();
                        assert_eq!(lab_apply(&mut trial,bits,mode),expected);
                        lab_same_state(&trial,&oracle);
                        count += 1;
                    }
                }
            }
        }
    }
    eprintln!("NATIVE_GRIND_TEST\t{{\"checks\":{},\"packing_width\":{}}}", count, LabPacked::WIDTH);
}

pub(crate) fn accelerated_grind<C>(challenger: &mut C, bits: usize) -> C::Witness
where C: GrindingChallenger + Clone + Sync + 'static {
    let start = std::time::Instant::now();
    let w = lab_original_accelerated_grind(challenger,bits);
    eprintln!("NATIVE_GRIND\t{{\"kind\":\"whir\",\"bits\":{},\"us\":{}}}",bits,start.elapsed().as_micros());
    w
}

pub(crate) fn deterministic_grind<F,C>(challenger: &mut C, bits: usize) -> F
where F: p3_field::PrimeField64 + Send + Sync,
      C: GrindingChallenger<Witness=F> + Clone + Sync + 'static {
    let mode = std::env::var("ZIREN_LAB_GRIND").unwrap_or_else(|_| "reference".into());
    assert!(matches!(mode.as_str(), "reference" | "ordered-clone" | "ordered-scalar" | "ordered-packed" | "shadow"));
    if mode == "shadow" { lab_selftest(); }
    let start = std::time::Instant::now();
    let mut applied = "reference";
    let w = if mode != "reference" && grind_accelerator_for::<C>().is_none() {
        if let Some(c) = (challenger as &mut dyn core::any::Any).downcast_mut::<LabChallenger>() {
            let w = if mode == "shadow" {
                let mut scalar = c.clone();
                let expected = lab_original_deterministic_grind::<LabVal,_>(&mut scalar,bits);
                for method in ["ordered-clone","ordered-scalar","ordered-packed"] {
                    let mut q = c.clone();
                    assert_eq!(lab_apply(&mut q,bits,method),expected);
                    lab_same_state(&q,&scalar);
                }
                assert!(c.check_witness(bits,expected));
                lab_same_state(c,&scalar);
                expected
            } else { lab_apply(c,bits,&mode) };
            applied = mode.as_str();
            // Exact challenger type proves that its associated Witness is
            // LabVal. Downcast the witness too, without unsafe casts.
            *(&w as &dyn core::any::Any).downcast_ref::<F>().expect("witness type")
        } else { lab_original_deterministic_grind(challenger,bits) }
    } else { lab_original_deterministic_grind(challenger,bits) };
    eprintln!("NATIVE_GRIND\t{{\"kind\":\"logup\",\"mode\":\"{}\",\"bits\":{},\"us\":{},\"witness\":{},\"packing_width\":{},\"pool_threads\":{}}}",
              applied,bits,start.elapsed().as_micros(),w.as_canonical_u64(),LabPacked::WIDTH,
              p3_maybe_rayon::prelude::current_num_threads());
    w
}
