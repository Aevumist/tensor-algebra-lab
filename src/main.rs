mod structured;

use std::hint::black_box;
use std::time::{Duration, Instant};

const P: u32 = 2_013_265_921;
const P64: u64 = P as u64;

#[inline]
fn add(a: u32, b: u32) -> u32 {
    let s = a + b;
    if s >= P { s - P } else { s }
}
#[inline]
fn sub(a: u32, b: u32) -> u32 {
    if a >= b { a - b } else { a + P - b }
}
#[inline]
fn mul(a: u32, b: u32) -> u32 {
    (u64::from(a) * u64::from(b) % P64) as u32
}
#[inline]
fn dot_mod(a: &[u32], b: &[u32]) -> u32 {
    a.iter().zip(b).fold(0, |s, (&x, &y)| add(s, mul(x, y)))
}
// Four canonical products plus a canonical residue fit in u64.
#[inline]
fn dot_lazy(a: &[u32], b: &[u32]) -> u32 {
    debug_assert_eq!(a.len(), b.len());
    let mut s = 0u64;
    for (aa, bb) in a.chunks(4).zip(b.chunks(4)) {
        for (&x, &y) in aa.iter().zip(bb) {
            s += u64::from(x) * u64::from(y);
        }
        s %= P64;
    }
    s as u32
}
fn bit(x: usize, i: usize) -> usize { (x >> i) & 1 }
fn embed(x: usize, positions: &[usize], base: usize, stride: usize) -> usize {
    positions.iter().enumerate().map(|(i, &t)| bit(x, i) * stride * base.pow(t as u32)).sum()
}

struct Sector {
    rows: usize,
    inner: usize,
    pair_dim: usize,
    a: Vec<usize>,
    bt: Vec<usize>,
    z: Vec<usize>,
}
struct Plan {
    k: usize,
    sectors: Vec<Sector>,
}
impl Plan {
    fn new(k: usize) -> Self {
        assert!((1..=8).contains(&k));
        let mut sectors = Vec::new();
        for mask in 0..1usize << k {
            let outer: Vec<_> = (0..k).filter(|&t| bit(mask, t) == 0).collect();
            let middle: Vec<_> = (0..k).filter(|&t| bit(mask, t) != 0).collect();
            let rows = 1 << outer.len();
            let inner = 1 << middle.len();
            let pair_dim = middle.first().copied().unwrap_or(0);
            let y_base: usize = middle.iter().map(|&t| 4usize.pow(t as u32)).sum();
            let z_base: usize = middle.iter().map(|&t| 2 * 5usize.pow(t as u32)).sum();
            let mut a = Vec::with_capacity(rows * inner);
            let mut bt = Vec::with_capacity(rows * inner);
            let mut z = Vec::with_capacity(rows * rows);
            for i in 0..rows {
                for s in 0..inner {
                    a.push(embed(i, &outer, 2, 1) + embed(s, &middle, 2, 1));
                    bt.push(y_base + embed(i, &outer, 4, 3) + embed(s, &middle, 4, 1));
                }
                for j in 0..rows {
                    z.push(z_base + embed(i, &outer, 5, 1) + embed(j, &outer, 5, 3));
                }
            }
            sectors.push(Sector { rows, inner, pair_dim, a, bt, z });
        }
        Self { k, sectors }
    }
}

#[derive(Clone, Copy, Debug)]
enum Method { Modular, Lazy, Winograd, SharedWinograd, Factored, Streaming }
const METHODS: [Method; 6] = [
    Method::Modular, Method::Lazy, Method::Winograd, Method::SharedWinograd,
    Method::Factored, Method::Streaming,
];
struct Plans { expanded: Plan, factored: structured::Plan }
impl Plans {
    fn new(k: usize) -> Self {
        Self { expanded: Plan::new(k), factored: structured::Plan::new(k) }
    }
    fn evaluate(&self,x:&[u32],y:&[u32],method:Method) -> Vec<u32> {
        match method {
            Method::Factored => self.factored.compute(x,y),
            Method::Streaming => structured::streaming(self.expanded.k,x,y),
            _ => compute(&self.expanded,x,y,method),
        }
    }
}
fn fresh(k:usize,x:&[u32],y:&[u32],method:Method)->Vec<u32>{
    match method {
        Method::Factored => structured::Plan::new(k).compute(x,y),
        Method::Streaming => structured::streaming(k,x,y),
        _ => compute(&Plan::new(k),x,y,method),
    }
}

fn compute(plan: &Plan, x: &[u32], y: &[u32], method: Method) -> Vec<u32> {
    assert_eq!(x.len(), 1 << plan.k);
    assert_eq!(y.len(), 4usize.pow(plan.k as u32));
    let mut output = vec![0; 5usize.pow(plan.k as u32)];
    let shared = matches!(method, Method::SharedWinograd);
    // A canonical residue is always below this sentinel.
    let mut cache = if shared { vec![u32::MAX; plan.k * x.len()] } else { Vec::new() };
    let mut a = Vec::new();
    let mut bt = Vec::new();
    let mut row = Vec::new();
    let mut col = Vec::new();
    for g in &plan.sectors {
        let r = g.rows;
        let h = g.inner;
        a.clear();
        a.extend(g.a.iter().map(|&i| x[i]));
        bt.clear();
        bt.extend(g.bt.iter().map(|&i| y[i]));
        let winograd = matches!(method, Method::Winograd | Method::SharedWinograd) && r >= 4 && h >= 2;
        if winograd {
            row.clear();
            col.clear();
            for i in 0..r {
                let mut left = 0;
                let mut right = 0;
                for t in (0..h).step_by(2) {
                    let q = i * h + t;
                    let key = g.pair_dim * x.len() + g.a[q];
                    let p = if shared && cache[key] != u32::MAX {
                        cache[key]
                    } else {
                        let p = mul(a[q], a[q + 1]);
                        if shared { cache[key] = p; }
                        p
                    };
                    left = add(left, p);
                    right = add(right, mul(bt[q], bt[q + 1]));
                }
                row.push(left);
                col.push(right);
            }
        }
        for i in 0..r {
            let aa = &a[i * h..(i + 1) * h];
            for j in 0..r {
                let bb = &bt[j * h..(j + 1) * h];
                let v = if winograd {
                    // Accumulate at most four mixed products before reducing.
                    let mut s = 0u64;
                    for t in (0..h).step_by(2) {
                        s += u64::from(add(aa[t], bb[t + 1])) * u64::from(add(aa[t + 1], bb[t]));
                        if t % 8 == 6 { s %= P64; }
                    }
                    sub(sub((s % P64) as u32, row[i]), col[j])
                } else if matches!(method, Method::Modular) {
                    dot_mod(aa, bb)
                } else {
                    dot_lazy(aa, bb)
                };
                output[g.z[i * r + j]] = v;
            }
        }
    }
    output
}

// Independent direct tensor-product coefficient oracle. No sector plan or matrix kernel.
fn reference(k: usize, x: &[u32], y: &[u32]) -> Vec<u32> {
    let mut z = vec![0; 5usize.pow(k as u32)];
    for (j, &b) in y.iter().enumerate() {
        for (i, &a) in x.iter().enumerate() {
            let mut oi = 0;
            let mut valid = true;
            for t in 0..k {
                let xd = bit(i, t);
                let yd = (j >> (2 * t)) & 3;
                let digit = if yd == 1 || yd == 2 {
                    if xd != yd - 1 { valid = false; break; }
                    2
                } else { yd + xd };
                oi += digit * 5usize.pow(t as u32);
            }
            if valid { z[oi] = add(z[oi], mul(a, b)); }
        }
    }
    z
}
fn input(k: usize, seed: u64) -> (Vec<u32>, Vec<u32>) {
    let mut s = seed;
    let mut next = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((s >> 32) % P64) as u32
    };
    ((0..1usize << k).map(|_| next()).collect(), (0..4usize.pow(k as u32)).map(|_| next()).collect())
}
fn verify(k: usize, x: &[u32], y: &[u32], plan: &Plans) {
    let want = reference(k, x, y);
    for method in METHODS {
        assert_eq!(plan.evaluate(x, y, method), want, "k={k} {method:?}");
    }
}
fn verify_all() {
    assert!(4u128 * u128::from(P - 1).pow(2) + u128::from(P - 1) <= u128::from(u64::MAX));
    let mut pairs = 0;
    for k in 1..=3 {
        let plan = Plans::new(k);
        for i in 0..1usize << k {
            for j in 0..4usize.pow(k as u32) {
                let mut x = vec![0; 1 << k];
                let mut y = vec![0; 4usize.pow(k as u32)];
                x[i] = 1; y[j] = 1;
                verify(k, &x, &y, &plan);
                pairs += 1;
            }
        }
    }
    let mut dense = 0;
    for k in 1..=8 {
        let plan = Plans::new(k);
        for seed in [1, 9, 12345, 999999] {
            let (x, y) = input(k, seed);
            verify(k, &x, &y, &plan);
            dense += 1;
        }
        let x = vec![P - 1; 1 << k];
        let y = vec![P - 1; 4usize.pow(k as u32)];
        verify(k, &x, &y, &plan);
        dense += 1;
    }
    eprintln!("verified {pairs} basis pairs and {dense} dense/edge pairs across all six methods");
}
fn elapsed(k: usize, x: &[u32], y: &[u32], plan: &Plans, method: Method, cold: bool, reps: usize) -> Duration {
    let start = Instant::now();
    for _ in 0..reps {
        let xx = black_box(x);
        let yy = black_box(y);
        if cold {
            black_box(fresh(black_box(k), xx, yy, method));
        } else {
            black_box(black_box(plan).evaluate(xx, yy, method));
        }
    }
    start.elapsed()
}
fn bench(min: usize, max: usize) {
    assert!(1 <= min && min <= max && max <= 8);
    println!("k,mode,method,samples,repetitions,median_ns,min_ns,max_ns");
    for k in min..=max {
        let plan = Plans::new(k);
        let (x, y) = input(k, 2026);
        verify(k, &x, &y, &plan);
        for cold in [true, false] {
            let mut reps = [1; METHODS.len()];
            let mut values: [Vec<f64>; METHODS.len()] = std::array::from_fn(|_| Vec::new());
            for (i, method) in METHODS.into_iter().enumerate() {
                // Calibrate each candidate, including one untimed-for-report warm-up.
                loop {
                    let dt = elapsed(k, &x, &y, &plan, method, cold, reps[i]);
                    if dt >= Duration::from_millis(20) || reps[i] >= 65536 { break; }
                    reps[i] *= 2;
                }
            }
            // Rotate order to reduce fixed thermal/order bias.
            for sample in 0..9 {
                for j in 0..METHODS.len() {
                    let i = (sample + j) % METHODS.len();
                    let ns = elapsed(k, &x, &y, &plan, METHODS[i], cold, reps[i]).as_secs_f64() * 1e9;
                    values[i].push(ns / reps[i] as f64);
                }
            }
            for (i, method) in METHODS.into_iter().enumerate() {
                let v = &mut values[i];
                v.sort_by(f64::total_cmp);
                let mode = if cold { "fresh_plan" } else { "reused_plan" };
                println!("{k},{mode},{method:?},{},{},{:.1},{:.1},{:.1}", v.len(), reps[i], v[v.len()/2], v[0], v[v.len()-1]);
            }
        }
    }
}
fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("verify") => verify_all(),
        Some("bench") => {
            let min = args.get(2).map(|s| s.parse().expect("min k")).unwrap_or(1);
            let max = args.get(3).map(|s| s.parse().expect("max k")).unwrap_or(8);
            bench(min, max);
        }
        _ => { eprintln!("usage: tensor-algebra-lab verify | bench [min-k] [max-k]"); std::process::exit(2); }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_methods() { verify_all(); }
    #[test]
    fn field_boundary() {
        assert_eq!(add(P-1, P-1), P-2);
        assert_eq!(sub(0, P-1), 1);
        assert_eq!(mul(P-1, P-1), 1);
        assert_eq!(dot_lazy(&[P-1; 9], &[P-1; 9]), 9);
    }
}
