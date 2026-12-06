// Public recursion-program qualification; no downstream product inputs.
use std::{env, fs, path::Path, sync::Arc, time::Instant};
use p3_field::{BasedVectorSpace, PrimeCharacteristicRing};
use p3_koala_bear::Poseidon2InternalLayerKoalaBear;
use p3_symmetric::Permutation;
use rand::{rngs::StdRng, Rng, SeedableRng};
use sha2::{Digest, Sha256};
use zkm_pcs::{
    inner_perm, koala_bear_poseidon2::KoalaBearPoseidon2, CpuProver, MachineProof,
    MachineProver, StarkGenericConfig, StarkMachine, StarkVerifyingKey, ZKMCoreOpts,
};
use zkm_recursion_core::{
    machine::RecursionAir, runtime::instruction as instr, setup_digest, ExtAluOpcode,
    Instruction, MemAccessKind, RawProgram, RecursionProgram, Runtime,
};

type SC = KoalaBearPoseidon2;
type F = <SC as StarkGenericConfig>::Val;
type EF = <SC as StarkGenericConfig>::Challenge;
type A = RecursionAir<F, 3>;
const REV: &str = "d991994cb289fa335270f2b8f214132ddc1bc5f8";
const PROFILE: &str = "43b859fc7a41af3177b0fac817f4c04c71d89ea03baf69293f3839cf5367718d";

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}
fn sha(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}
fn random_ext(rng: &mut StdRng) -> EF {
    let inner: [F; 5] = std::array::from_fn(|_| F::from_u64(rng.gen::<u64>()));
    EF::from_basis_coefficients_slice(&inner).unwrap()
}
fn fixture(workload: &str) -> RecursionProgram<F> {
    let mut rng = StdRng::seed_from_u64(0xDEADBEEF);
    let mut v: Vec<Instruction<F>> = Vec::new();
    let mut addr = 0u32;
    match workload {
        "four-ops" => {
            // Same instruction sequence and seed as upstream alu_ext::tests::four_ops.
            for _ in 0..1000 {
                let q = random_ext(&mut rng);
                let b = random_ext(&mut rng);
                assert_ne!(b, EF::ZERO);
                let a = b * q;
                v.extend([
                    instr::mem_ext(MemAccessKind::Write, 4, addr, a),
                    instr::mem_ext(MemAccessKind::Write, 4, addr + 1, b),
                    instr::ext_alu(ExtAluOpcode::AddE, 1, addr + 2, addr, addr + 1),
                    instr::mem_ext(MemAccessKind::Read, 1, addr + 2, a + b),
                    instr::ext_alu(ExtAluOpcode::SubE, 1, addr + 3, addr, addr + 1),
                    instr::mem_ext(MemAccessKind::Read, 1, addr + 3, a - b),
                    instr::ext_alu(ExtAluOpcode::MulE, 1, addr + 4, addr, addr + 1),
                    instr::mem_ext(MemAccessKind::Read, 1, addr + 4, a * b),
                    instr::ext_alu(ExtAluOpcode::DivE, 1, addr + 5, addr, addr + 1),
                    instr::mem_ext(MemAccessKind::Read, 1, addr + 5, q),
                ]);
                addr += 6;
            }
        }
        "mixed" => {
            // Valid public program with constant and variable selector blocks.
            // It is not a Normalize or Compose child-proof workload.
            for i in 0..4096u32 {
                let q = random_ext(&mut rng);
                let b = random_ext(&mut rng);
                assert_ne!(b, EF::ZERO);
                let a = b * q;
                let kind = if i / 64 % 2 == 0 { i / 128 % 4 } else { (i + i / 16) % 4 };
                let (op, out) = match kind {
                    0 => (ExtAluOpcode::AddE, a + b),
                    1 => (ExtAluOpcode::SubE, a - b),
                    2 => (ExtAluOpcode::MulE, a * b),
                    _ => (ExtAluOpcode::DivE, q),
                };
                v.extend([
                    instr::mem_ext(MemAccessKind::Write, 1, addr, a),
                    instr::mem_ext(MemAccessKind::Write, 1, addr + 1, b),
                    instr::ext_alu(op, 1, addr + 2, addr, addr + 1),
                    instr::mem_ext(MemAccessKind::Read, 1, addr + 2, out),
                ]);
                addr += 3;
            }
            let perm = inner_perm();
            for _ in 0..512 {
                let input: [F; 16] = std::array::from_fn(|_| F::from_u64(rng.gen::<u64>()));
                let output = perm.permute(input);
                for i in 0..16 {
                    v.push(instr::mem_single(MemAccessKind::Write, 1, addr + i as u32, input[i]));
                }
                v.push(instr::poseidon2([1; 16], std::array::from_fn(|i| addr + 16 + i as u32),
                    std::array::from_fn(|i| addr + i as u32)));
                for i in 0..16 {
                    v.push(instr::mem_single(MemAccessKind::Read, 1, addr + 16 + i as u32, output[i]));
                }
                addr += 32;
            }
        }
        _ => panic!("unknown workload"),
    }
    let mut p = RecursionProgram::new(RawProgram::from_linear(v), 0, Vec::new(), None);
    p.total_memory = p.computed_total_memory();
    p
}
fn machine(geometry: &str) -> StarkMachine<SC, A> {
    let pins = match geometry {
        "dynamic" => None,
        "class0" => Some(zkm_pcs::jagged::RECURSION_PIN_CLASSES[0]),
        _ => panic!("unknown geometry"),
    };
    A::compress_machine(SC::default()).with_recursion_pins(pins)
}
fn verify_file(geometry: &str, proof_path: &Path, vk_path: &Path) {
    let machine = machine(geometry);
    let bytes = fs::read(proof_path).unwrap();
    let proof: MachineProof<SC> = bincode::deserialize(&bytes).unwrap();
    let vk: StarkVerifyingKey<SC> = bincode::deserialize(&fs::read(vk_path).unwrap()).unwrap();
    assert_eq!(proof.shard_proofs.len(), 1);
    assert!(proof.global_proofs.is_empty());
    let start = Instant::now();
    machine.verify(&vk, &proof, &mut machine.config().challenger()).expect("valid serialized proof");
    let verify_us = start.elapsed().as_micros();
    let mut bad = proof.clone();
    bad.shard_proofs[0].jagged_shard_proof.zerocheck_proof.univariate_polys[0].coefficients[1] += EF::ONE;
    assert!(machine.verify(&vk, &bad, &mut machine.config().challenger()).is_err(), "changed skip message accepted");
    drop(bad);
    let mut bad = proof;
    bad.shard_proofs[0].jagged_shard_proof.main_commitment[0] += F::ONE;
    assert!(machine.verify(&vk, &bad, &mut machine.config().challenger()).is_err(), "changed commitment accepted");
    println!("NATIVE_VERIFY\t{{\"proof_sha256\":\"{}\",\"verify_us\":{},\"rejections\":2}}", sha(&bytes), verify_us);
}
fn prove(workload: &str, geometry: &str, out: &Path) {
    let total = Instant::now();
    let start = Instant::now();
    let program = Arc::new(fixture(workload));
    let program_us = start.elapsed().as_micros();
    let digest = hex(&setup_digest(&program));
    let instructions = program.instruction_count();
    let start = Instant::now();
    let mut runtime = Runtime::<F, EF, Poseidon2InternalLayerKoalaBear<16>>::new(program.clone(), SC::new().perm);
    runtime.run().unwrap();
    let runtime_us = start.elapsed().as_micros();
    let start = Instant::now();
    let machine = machine(geometry);
    let (pk, vk) = machine.setup(&program);
    let setup_us = start.elapsed().as_micros();
    let prover = CpuProver::new(machine);
    let mut challenger = prover.machine().config().challenger();
    let start = Instant::now();
    let proof = prover.prove(&pk, vec![runtime.record], &mut challenger, ZKMCoreOpts::default()).unwrap();
    let prove_us = start.elapsed().as_micros();
    let total_us = total.elapsed().as_micros();
    assert_eq!(proof.shard_proofs.len(), 1);
    assert!(proof.global_proofs.is_empty());
    let shard = &proof.shard_proofs[0].jagged_shard_proof;
    let skip = &shard.zerocheck_proof.univariate_polys[0].coefficients;
    assert_eq!(skip.len(), zkm_pcs::shard_level::univariate_skip::SKIP_POLY_LEN);
    let skip_sha = sha(&bincode::serialize(skip).unwrap());
    let commitment_sha = sha(&bincode::serialize(&shard.main_commitment).unwrap());
    let bytes = bincode::serialize(&proof).unwrap();
    fs::write(out.join("proof.bin"), &bytes).unwrap();
    fs::write(out.join("vk.bin"), bincode::serialize(&vk).unwrap()).unwrap();
    let heights = shard.chip_heights.iter().map(|(name, h)| format!("\"{name}\":{h}")).collect::<Vec<_>>().join(",");
    println!(concat!("NATIVE_PROVE\t{{\"upstream\":\"{}\",\"protocol_profile\":\"{}\",",
        "\"workload\":\"{}\",\"geometry\":\"{}\",\"program_sha256\":\"{}\",\"instructions\":{},",
        "\"program_us\":{},\"runtime_us\":{},\"setup_us\":{},\"prove_us\":{},\"total_to_proof_us\":{},",
        "\"proof_bytes\":{},\"proof_sha256\":\"{}\",\"skip_sha256\":\"{}\",\"commitment_sha256\":\"{}\",\"chip_heights\":{{{}}}}}"),
        REV, PROFILE, workload, geometry, digest, instructions, program_us, runtime_us, setup_us,
        prove_us, total_us, bytes.len(), sha(&bytes), skip_sha, commitment_sha, heights);
}
fn main() {
    assert_eq!(zkm_pcs::profile::transcript_profile_digest_hex(), PROFILE, "non-pinned transcript configuration");
    zkm_core_machine::utils::setup_logger();
    let a: Vec<String> = env::args().collect();
    match a.as_slice() {
        [_, mode, workload, geometry, out] if mode == "prove" => prove(workload, geometry, Path::new(out)),
        [_, mode, geometry, proof, vk] if mode == "verify" => verify_file(geometry, Path::new(proof), Path::new(vk)),
        _ => panic!("usage: prove WORKLOAD GEOMETRY OUT | verify GEOMETRY PROOF VK"),
    }
}
