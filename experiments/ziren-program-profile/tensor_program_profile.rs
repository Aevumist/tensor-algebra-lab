//! Trial binary for the pinned public Ziren checkout. Compiles public dummy-shaped
//! recursion programs only. Never executes a guest, runtime witness, or proof.
use std::{
    borrow::Borrow,
    collections::BTreeMap,
    fs::OpenOptions,
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

use p3_air::BaseAir;
use p3_field::PrimeField32;
use p3_koala_bear::KoalaBear as F;
use p3_matrix::Matrix;
use serde_json::{json, Value};
use zkm_core_machine::{mips::MipsAir, utils::next_power_of_two};
use zkm_pcs::{air::MachineAir, jagged::RecursionPins, StarkGenericConfig, StarkMachine};
use zkm_primitives::types::RecursionProgramType;
use zkm_prover::{
    shapes::ZKMProofShape, CompressAir, CompressedSC, CoreSC, InnerSC, OuterSC, ShrinkAir, ShrinkSC,
    WrapAir, REDUCE_BATCH_SIZE,
};
use zkm_recursion_circuit::{
    machine::{
        programs::{build_compose_program, build_normalize_program, build_wrap_program},
        wrap::verify_wrap_jagged,
        PublicValuesOutputDigest, ZKMCompressWithVkeyShape, ZKMCompressWitnessValues,
        ZKMCoreWitnessValues, ZKMWrapWitnessValues,
    },
    witness::Witnessable,
    WrapConfig,
};
use zkm_recursion_compiler::{circuit::AsmCompiler, ir::Builder};
use zkm_recursion_core::{
    chips::{
        alu_base::{BaseAluChip, BaseAluPreprocessedCols},
        alu_ext::{ExtAluChip, ExtAluPreprocessedCols},
    },
    machine::RecursionAir,
    setup_digest,
    shape::{RecursionShape, RecursionShapeConfig},
    RecursionProgram, VK_MERKLE_TREE_HEIGHT,
};

const REV: &str = "d991994cb289fa335270f2b8f214132ddc1bc5f8";
type ShapeConfig = RecursionShapeConfig<F, CompressAir<F>>;

fn new_file(path: &Path) -> BufWriter<std::fs::File> {
    BufWriter::with_capacity(1 << 20, OpenOptions::new().write(true).create_new(true).open(path).expect("create output"))
}

// Use the original chip's actual preprocessor and typed column access. The wire
// format has logical columns, not a dump of repr(C), Rust padding or Montgomery words.
macro_rules! export_alu {
    ($func:ident, $chip:expr, $cols:ident, $inner:expr, $name:literal, $count:ident) => {
        fn $func(program: &RecursionProgram<F>, out: &Path) {
            let chip = $chip;
            let matrix = <_ as MachineAir<F>>::generate_preprocessed_trace(&chip, program)
                .expect("ALU preprocessed table");
            assert_eq!(matrix.width(), 40);
            assert_eq!(matrix.values.len(), matrix.height() * 40);
            let count = program.event_counts.$count;
            assert_eq!(Some(matrix.height()), <_ as MachineAir<F>>::preprocessed_num_rows(&chip, program, count));
            let mut dst = new_file(&out.join(concat!($name, ".prep.bin")));
            dst.write_all(b"ZPREP001").unwrap();
            dst.write_all(&($inner as u32).to_le_bytes()).unwrap();
            dst.write_all(&40u32.to_le_bytes()).unwrap();
            dst.write_all(&(matrix.height() as u64).to_le_bytes()).unwrap();
            dst.write_all(&(count as u64).to_le_bytes()).unwrap();
            for row in matrix.values.chunks_exact(40) {
                let cols: &$cols<F> = row.borrow();
                let mut bytes = [0u8; 160];
                for (s, a) in cols.accesses.iter().enumerate() {
                    let words = [a.addrs.out.0, a.addrs.in1.0, a.addrs.in2.0,
                        a.is_add, a.is_sub, a.is_mul, a.is_div, a.is_div_active,
                        a.is_div_soundness, a.mult];
                    for (i, x) in words.iter().enumerate() {
                        let offset = (10*s+i)*4;
                        bytes[offset..offset+4].copy_from_slice(&x.as_canonical_u32().to_le_bytes());
                    }
                }
                dst.write_all(&bytes).unwrap();
            }
            dst.flush().unwrap();
        }
    };
}
export_alu!(dump_base, BaseAluChip, BaseAluPreprocessedCols, 1, "BaseAlu", base_alu_events);
export_alu!(dump_ext, ExtAluChip, ExtAluPreprocessedCols, 5, "ExtAlu", ext_alu_events);

fn profile<SC: StarkGenericConfig<Val = F>, const DEGREE: usize>(
    stage: &str, input: Value, program: RecursionProgram<F>,
    machine: &StarkMachine<SC, RecursionAir<F, DEGREE>>, build_ms: u128, out: &Path,
) {
    let heights: BTreeMap<_, _> = RecursionAir::<F, DEGREE>::heights(&program).into_iter().collect();
    let mut chips = Vec::new();
    for c in machine.chips() {
        let name = <_ as MachineAir<F>>::name(&c.air);
        let h = heights[&name];
        let fixed = program.fixed_rows(&c.air).expect("stage must pin emitted chip heights");
        assert!(h <= fixed);
        chips.push(json!({"chip": name, "organic_rows": h, "committed_rows": fixed,
            "main_width": <_ as BaseAir<F>>::width(&c.air),
            "prep_width": <_ as BaseAir<F>>::preprocessed_width(&c.air)}));
    }
    // The public program digest is a provenance label, not a verification of a proof.
    let digest = hex::encode(setup_digest(&program));
    dump_base(&program, out);
    dump_ext(&program, out);
    let result = json!({"schema": "ziren-public-program-v1", "upstream": REV, "stage": stage,
        "input": input, "program_setup_digest": digest,
        "instruction_count": program.instruction_count(), "build_ms": build_ms as u64,
        "chips": chips});
    let mut f = new_file(&out.join("program.json"));
    serde_json::to_writer(&mut f, &result).unwrap();
    writeln!(f).unwrap(); f.flush().unwrap();
}

// Same frozen SHRINK table sizes as ZKMProver::shrink_shape in the pinned
// wrap.rs. This is not RecursionAir::shrink_shape, which has different sizes.
fn shrink_shape() -> RecursionShape {
    [("BaseAlu", 1 << 18), ("ExtAlu", 1 << 18), ("MemoryConst", 1 << 19),
     ("MemoryVar", 1 << 18), ("Poseidon2WideDeg3", 1 << 18),
     ("PublicValues", 1 << 4), ("Select", 1 << 19)]
        .into_iter().map(|(n, h)| (n.to_string(), h)).collect::<BTreeMap<String, usize>>().into()
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 3, "usage: tensor_program_profile STAGE OUTPUT_DIRECTORY");
    let stage = args[1].as_str();
    let out = Path::new(&args[2]);
    assert!(out.is_dir());
    let t = Instant::now();
    let cfg = ShapeConfig::default();
    match stage {
        "normalize-min" | "normalize-median" | "normalize-max" => {
            let machine = MipsAir::<F>::machine(CoreSC::default());
            let widths: BTreeMap<_, _> = machine.chips().iter().map(|c| {
                (<_ as MachineAir<F>>::name(&c.air), <_ as BaseAir<F>>::width(&c.air) + <_ as BaseAir<F>>::preprocessed_width(&c.air))
            }).collect();
            let mut candidates: Vec<_> = ZKMProofShape::generate_normalize(&machine).into_iter().map(|s| {
                let ZKMProofShape::Normalize(shape) = s else { panic!("unexpected normalize shape") };
                let area: u128 = shape.inner.iter().map(|(n, h)| widths[n] as u128 * *h as u128).sum();
                (area, shape)
            }).collect();
            assert!(!candidates.is_empty());
            // Retain the selected upstream row ordering. Only rank candidates by area.
            candidates.sort_by(|a,b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            let index = match stage {"normalize-min" => 0, "normalize-median" => candidates.len()/2, _ => candidates.len()-1};
            let (area, shape) = &candidates[index];
            let input = json!({"selection": "enumerated_shape_sorted_by_input_trace_cells", "index": index,
                "candidate_count": candidates.len(), "input_trace_cells": *area as u64, "rows": shape.inner});
            let witness = ZKMCoreWitnessValues::dummy_rows(&machine, &shape.inner, false);
            let mut program = build_normalize_program(&machine, &witness, machine.max_log_row_count());
            cfg.fix_shape_kind(&mut program, "normalize");
            let ms = t.elapsed().as_millis();
            drop(witness); drop(candidates); drop(machine);
            let output = CompressAir::<F>::compress_machine(InnerSC::default());
            profile(stage, input, program, &output, ms, out);
        }
        "compose-1" | "compose-3" => {
            let arity = if stage == "compose-1" {1} else {REDUCE_BATCH_SIZE};
            assert_eq!(REDUCE_BATCH_SIZE, 3);
            let mut child = ShapeConfig::as_ordered_shape(&cfg.all_shapes()[0]);
            child.inner.sort();
            let input = json!({"arity": arity, "pin_class": 0, "child_rows": child.inner, "vk_membership_assertions": true});
            let shape = ZKMCompressWithVkeyShape {compress_shape: vec![child; arity].into(), merkle_tree_height: VK_MERKLE_TREE_HEIGHT};
            let machine = CompressAir::<F>::compress_machine(InnerSC::default());
            let witness = ZKMCompressWitnessValues::<InnerSC>::dummy(&machine, &shape);
            let mut program = build_compose_program(&machine, &witness, machine.max_log_row_count(), true, PublicValuesOutputDigest::Reduce);
            cfg.fix_shape_kind(&mut program, "compose");
            let ms = t.elapsed().as_millis(); drop(witness);
            profile(stage, input, program, &machine, ms, out);
        }
        "shrink" => {
            let class = RecursionPins::ROOT_CLASS;
            let mut child = ShapeConfig::as_ordered_shape(&cfg.all_shapes()[class]); child.inner.sort();
            let input = json!({"arity": 1, "pin_class": class, "child_rows": child.inner, "vk_membership_assertions": true});
            let shape = ZKMCompressWithVkeyShape {compress_shape: vec![child].into(), merkle_tree_height: VK_MERKLE_TREE_HEIGHT};
            let machine = CompressAir::<F>::compress_machine(CompressedSC::default());
            let witness = ZKMWrapWitnessValues::<CompressedSC>::dummy(&machine, &shape);
            let mut program = build_wrap_program(&machine, &witness, machine.max_log_row_count(), true);
            let caps = shrink_shape(); let rows = caps.clone_into_hash_map();
            for (name,h) in ShrinkAir::<F>::heights(&program) { if let Some(cap) = rows.get(&name) {assert!(h<=*cap);} else {assert_eq!(h,0);} }
            *program.shape_mut() = Some(caps);
            let ms = t.elapsed().as_millis(); drop(witness); drop(machine);
            let output = ShrinkAir::<F>::shrink_machine(ShrinkSC::compressed());
            profile(stage, input, program, &output, ms, out);
        }
        "wrap" => {
            // Match the pinned actual wrap_program path, not build_wrap_program
            // (which produces a SHRINK program with InnerConfig).
            let mut child = ShapeConfig::as_ordered_shape(&shrink_shape().clone_into_hash_map()); child.inner.sort();
            let input = json!({"arity": 1, "child_rows": child.inner, "vk_membership_assertions": true});
            let shape = ZKMCompressWithVkeyShape {compress_shape: vec![child].into(), merkle_tree_height: VK_MERKLE_TREE_HEIGHT};
            let machine = ShrinkAir::<F>::shrink_machine(ShrinkSC::compressed());
            let witness = ZKMWrapWitnessValues::<ShrinkSC>::dummy(&machine, &shape);
            let mut builder = Builder::<WrapConfig>::new(RecursionProgramType::Wrap);
            let var = witness.read(&mut builder);
            verify_wrap_jagged::<WrapConfig, ShrinkSC, _>(&mut builder, var, &machine, true,
                machine.max_log_row_count(), PublicValuesOutputDigest::ReduceToRoot);
            let mut program = AsmCompiler::<WrapConfig>::default().compile(builder.into_operations());
            drop(witness); drop(machine);
            let output = WrapAir::<F>::wrap_machine(OuterSC::default());
            let rows: BTreeMap<_, _> = WrapAir::<F>::heights(&program).into_iter()
                .filter(|(n, _)| output.chips().iter().any(|c| <_ as MachineAir<F>>::name(&c.air) == *n))
                .map(|(n,h)| {let rows = next_power_of_two(h, None, &n); (n,rows)}).collect();
            *program.shape_mut() = Some(rows.into());
            profile(stage, input, program, &output, t.elapsed().as_millis(), out);
        }
        _ => panic!("unknown stage"),
    }
}
