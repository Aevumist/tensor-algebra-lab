//! Valid-child Normalize trial: public MIPS fixture, actual upstream verifier.
//! No dummy proof or production VK allowlist. The output is an incomplete
//! normalization segment; global proof composition is deliberately separate.
use std::{env, fs, path::Path, sync::Arc, time::Instant};
use p3_field::{PrimeCharacteristicRing, PrimeField32};
use p3_koala_bear::Poseidon2InternalLayerKoalaBear;
use zkm_core_executor::{Instruction, Opcode, Program, ZKMContext};
use zkm_core_machine::{io::ZKMStdin, mips::MipsAir, utils::prove_with_context};
use zkm_pcs::{
    koala_bear_poseidon2::KoalaBearPoseidon2, CpuProver, MachineProof, MachineProver,
    air::PublicValues, StarkGenericConfig, StarkMachine, StarkVerifyingKey, Word, ZKMCoreOpts,
};
use zkm_recursion_circuit::{
    machine::{core_jagged::ZKMCoreWitnessValues, programs::build_normalize_program},
    witness::{Witnessable, WitnessBlock},
};
use zkm_recursion_compiler::config::InnerConfig;
use zkm_recursion_core::{
    lab_bincode as bincode, lab_sha2::{Digest, Sha256},
    machine::RecursionAir, RecursionProgram, Runtime, setup_digest,
};

type SC=KoalaBearPoseidon2;
type F=<SC as StarkGenericConfig>::Val;
type EF=<SC as StarkGenericConfig>::Challenge;
type A=RecursionAir<F,3>;
const ENTRY_PC:u32=0x0040_0000;
const PROFILE:&str="43b859fc7a41af3177b0fac817f4c04c71d89ea03baf69293f3839cf5367718d";

fn hex(v:&[u8])->String {v.iter().map(|b|format!("{b:02x}")).collect()}
fn sha(v:&[u8])->String {hex(&Sha256::digest(v))}
fn put<T:serde::Serialize>(p:&Path,v:&T) {
    use std::io::Write;
    let mut file=std::io::BufWriter::new(fs::File::create(p).unwrap());
    bincode::serialize_into(&mut file,v).unwrap();
    file.flush().unwrap();
}
fn get<T:serde::de::DeserializeOwned>(p:&Path)->T {
    bincode::deserialize_from(std::io::BufReader::new(fs::File::open(p).unwrap())).unwrap()
}
fn vk_identity(vk:&StarkVerifyingKey<SC>)->String {
    // The serialized HashMap ordering is not a semantic VK difference.
    let order:std::collections::BTreeMap<_,_>=vk.chip_ordering.iter()
        .map(|(n,i)|(n.clone(),*i)).collect();
    sha(&bincode::serialize(&(&vk.commit,vk.pc_start,&vk.chip_information,order)).unwrap())
}
fn rec_machine(geometry:&str)->StarkMachine<SC,A> {
    let pins=match geometry {
        "dynamic"=>None,
        "class0"=>Some(zkm_pcs::jagged::RECURSION_PIN_CLASSES[0]),
        _=>panic!("unknown geometry"),
    };
    A::compress_machine(SC::default()).with_recursion_pins(pins)
}
fn prepare(out:&Path) {
    // The upstream public simple_program() instruction sequence, relocated
    // to an aligned nonzero entry/base. The recursive core verifier requires
    // every execution shard's start_pc to be nonzero. No guest artifacts,
    // external SDK or manufactured witness values.
    let guest=Program::new(vec![
        Instruction::new(Opcode::ADD,29,0,5,false,true),
        Instruction::new(Opcode::ADD,30,0,37,false,true),
        Instruction::new(Opcode::ADD,31,30,29,false,false),
    ],ENTRY_PC,ENTRY_PC);
    let prover=CpuProver::new(MipsAir::machine(SC::new()));
    let (pk,vk)=prover.setup(&guest);
    let start=Instant::now();
    let (proof,_,_)=prove_with_context(&prover,&pk,guest,&ZKMStdin::new(),
        ZKMCoreOpts::default(),ZKMContext::default()).expect("public core proof");
    let core_prove_us=start.elapsed().as_micros();
    let machine=prover.machine();
    let mut ch=machine.config().challenger();
    machine.verify(&vk,&proof,&mut ch).expect("full core proof including global proofs");
    let shard=proof.shard_proofs.first().expect("nonempty core proof");
    assert!(shard.contains_execution(),"first shard must execute guest");
    // Check the actual proof's public values, not just the fixture constants.
    // Normalize reads the inner jagged proof's PVs.
    use std::borrow::Borrow;
    let pv:&PublicValues<Word<F>,F>=shard.jagged_shard_proof.public_values.as_slice().borrow();
    assert_eq!(vk.pc_start,F::from_u32(ENTRY_PC),"nonzero VK entry PC");
    assert_eq!(pv.start_pc,vk.pc_start,"first execution shard starts at VK entry");
    assert_ne!(pv.start_pc,F::ZERO,"Normalize forbids zero execution start PC");
    assert_eq!(pv.shard,F::ONE,"first shard index");
    assert_eq!(pv.exit_code,F::ZERO,"successful guest execution");
    let start_pc=pv.start_pc.as_canonical_u32();
    let next_pc=pv.next_pc.as_canonical_u32();
    let mut ch=machine.config().challenger();
    vk.observe_into(&mut ch);
    let bindings:Vec<_>=proof.shard_proofs.iter().map(|s|machine.global_round_binding(s)).collect();
    let heads=machine.global_chain_heads(&ch,bindings.iter().map(Option::as_ref),
        proof.shard_proofs.iter().map(|s|s.global_chain_lane));
    assert_eq!(heads.len(),proof.shard_proofs.len()+1);
    // A public lab root parameter, not a membership proof or an assertion
    // that the normalize VK is in any production allowlist.
    let input=ZKMCoreWitnessValues{
        vk:vk.clone(),shard_proofs:vec![(*shard.jagged_shard_proof).clone()],
        is_complete:false,is_first_shard:true,vk_root:[F::ZERO;8],
        global_chain_heads:heads[0],global_round_lanes:vec![shard.global_chain_lane],
    };
    let start=Instant::now();
    let program=build_normalize_program(machine,&input,machine.max_log_row_count());
    let compile_us=start.elapsed().as_micros();
    assert!(program.total_memory>0);
    assert!(program.shape.is_none(),"the trial expects the organic compiler shape");
    let mut witness:Vec<WitnessBlock<InnerConfig>>=Vec::new();
    <ZKMCoreWitnessValues<SC> as Witnessable<InnerConfig>>::write(&input,&mut witness);
    put(&out.join("core-proof.bin"),&proof);
    put(&out.join("core-vk.bin"),&vk);
    put(&out.join("normalize-input.bin"),&input);
    put(&out.join("program.bin"),&program);
    put(&out.join("witness.bin"),&witness);
    let digest=hex(&setup_digest(&program));
    println!(concat!("NATIVE_PREPARE\t{{\"core_shards\":{},\"global_proofs\":{},",
        "\"core_prove_us\":{},\"compile_us\":{},\"program_sha256\":\"{}\",",
        "\"instructions\":{},\"witness_blocks\":{},\"start_pc\":{},\"next_pc\":{},\"is_complete\":false}}"),
        proof.shard_proofs.len(),proof.global_proofs.len(),core_prove_us,compile_us,
        digest,program.instruction_count(),witness.len(),start_pc,next_pc);
}
fn prove(geometry:&str,fixture:&Path,out:&Path) {
    let program:RecursionProgram<F>=get(&fixture.join("program.bin"));
    let witness:Vec<WitnessBlock<InnerConfig>>=get(&fixture.join("witness.bin"));
    let program=Arc::new(program);
    let digest=hex(&setup_digest(&program));
    let instructions=program.instruction_count();
    let witness_blocks=witness.len();
    let total=Instant::now();
    let mut runtime=Runtime::<F,EF,Poseidon2InternalLayerKoalaBear<16>>::new(
        program.clone(),SC::new().perm);
    runtime.witness_stream.extend(witness);
    runtime.run().expect("actual normalize verifier runtime");
    assert!(runtime.witness_stream.is_empty(),"witness stream not fully consumed");
    let runtime_us=total.elapsed().as_micros();
    let start=Instant::now();
    let machine=rec_machine(geometry);
    let (pk,vk)=machine.setup(&program);
    let setup_us=start.elapsed().as_micros();
    let prover=CpuProver::new(machine);
    let mut ch=prover.machine().config().challenger();
    let start=Instant::now();
    let proof=prover.prove(&pk,vec![runtime.record],&mut ch,ZKMCoreOpts::default())
        .expect("normalize recursion proof");
    let prove_us=start.elapsed().as_micros();
    let total_to_proof_us=total.elapsed().as_micros();
    assert_eq!(proof.shard_proofs.len(),1);
    assert!(proof.global_proofs.is_empty());
    let shard=&proof.shard_proofs[0].jagged_shard_proof;
    let heights=shard.chip_heights.iter().map(|(n,h)|format!("\"{n}\":{h}")).collect::<Vec<_>>().join(",");
    let bytes=bincode::serialize(&proof).unwrap();
    fs::write(out.join("proof.bin"),&bytes).unwrap();
    put(&out.join("vk.bin"),&vk);
    println!(concat!("NATIVE_NORMALIZE\t{{\"geometry\":\"{}\",\"program_sha256\":\"{}\",",
        "\"instructions\":{},\"witness_blocks\":{},\"runtime_us\":{},\"setup_us\":{},",
        "\"prove_us\":{},\"total_to_proof_us\":{},\"proof_bytes\":{},\"proof_sha256\":\"{}\",",
        "\"vk_identity\":\"{}\",\"chip_heights\":{{{}}}}}"),
        geometry,digest,instructions,witness_blocks,runtime_us,setup_us,prove_us,total_to_proof_us,
        bytes.len(),sha(&bytes),vk_identity(&vk),heights);
}
fn verify(geometry:&str,proof_file:&Path,vk_file:&Path) {
    let machine=rec_machine(geometry);
    let bytes=fs::read(proof_file).unwrap();
    let proof:MachineProof<SC>=bincode::deserialize(&bytes).unwrap();
    let vk:StarkVerifyingKey<SC>=get(vk_file);
    assert_eq!(proof.shard_proofs.len(),1);
    assert!(proof.global_proofs.is_empty());
    let start=Instant::now();
    machine.verify(&vk,&proof,&mut machine.config().challenger()).expect("verified normalize proof");
    let verify_us=start.elapsed().as_micros();
    let mut bad=proof.clone();
    bad.shard_proofs[0].jagged_shard_proof.zerocheck_proof.univariate_polys[0].coefficients[1]+=EF::ONE;
    assert!(machine.verify(&vk,&bad,&mut machine.config().challenger()).is_err());
    drop(bad);
    let mut bad=proof;
    bad.shard_proofs[0].jagged_shard_proof.main_commitment[0]+=F::ONE;
    assert!(machine.verify(&vk,&bad,&mut machine.config().challenger()).is_err());
    println!("NATIVE_NORMALIZE_VERIFY\t{{\"proof_sha256\":\"{}\",\"verify_us\":{},\"rejections\":2}}",
        sha(&bytes),verify_us);
}
fn main() {
    assert_eq!(zkm_pcs::profile::transcript_profile_digest_hex(),PROFILE);
    zkm_core_machine::utils::setup_logger();
    let a:Vec<String>=env::args().collect();
    match a.as_slice(){
        [_,m,out] if m=="prepare"=>prepare(Path::new(out)),
        [_,m,g,f,out] if m=="prove"=>prove(g,Path::new(f),Path::new(out)),
        [_,m,g,p,v] if m=="verify"=>verify(g,Path::new(p),Path::new(v)),
        _=>panic!("prepare OUT | prove GEOMETRY FIXTURE OUT | verify GEOMETRY PROOF VK"),
    }
}
