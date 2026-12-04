//! Exact single-threaded FRI fold candidates on canonical Montgomery residues.
//! Independent implementation, no zkVM dependency or proof-time claims.

use std::hint::black_box;
use std::time::{Duration, Instant};

const P: u32 = 2_013_265_921;
const P64: u64 = P as u64;
const R: u64 = 1 << 32;
const PR: u64 = P64 * R;
const R2: u32 = 1_172_168_163;
const RINV: u64 = 943_718_400;
const M: u32 = 0x8800_0001;
const FOLD: usize = 16;
const TERMS: usize = FOLD - 1;

type Ext = [u32; 4];
type Weights = [Ext; TERMS];
type DirectPlan = [[Ext; 4]; TERMS];
type NinePlan = [[u32; 9]; TERMS];

const _: () = assert!(4 * (P64 - 1) * (P64 - 1) < 2 * PR);
const _: () = assert!(PR + 2 * (P64 - 1) * (P64 - 1) < 2 * PR);

#[inline(always)]
const fn redc(t: u64) -> u32 {
    debug_assert!(t < PR);
    let q = (t as u32).wrapping_neg().wrapping_mul(M);
    let u = ((t + q as u64 * P64) >> 32) as u32;
    if u >= P { u - P } else { u }
}

#[inline]
const fn encode(a: u32) -> u32 {
    redc(a as u64 * R2 as u64)
}

const ONE: u32 = encode(1);
const NBETA: u32 = encode(P - 11);

#[inline(always)]
fn add(a: u32, b: u32) -> u32 {
    let s = a + b;
    if s >= P { s - P } else { s }
}

#[inline(always)]
fn sub(a: u32, b: u32) -> u32 {
    if a >= b { a - b } else { a + P - b }
}

#[inline(always)]
fn mul(a: u32, b: u32) -> u32 {
    redc(u64::from(a) * u64::from(b))
}

// Preserve the unreduced R^2-scaled sum, not an R-scaled field value.
// Each group contains at most four raw products and is below 2*p*R.
// Both normalized operands of the subsequent addition are below p*R.
#[inline(always)]
fn normalize(t: u64) -> u64 {
    debug_assert!(t < 2 * PR);
    if t >= PR { t - PR } else { t }
}

#[inline(always)]
fn merge_group(acc: u64, group: u64) -> u64 {
    debug_assert!(acc < PR);
    normalize(acc + normalize(group))
}

#[inline(always)]
fn add_ext(a: Ext, b: Ext) -> Ext {
    std::array::from_fn(|i| add(a[i], b[i]))
}

// Schoolbook extension multiplication, grouped by wrapped degree.
// This models the pinned upstream scalar arithmetic, not its Rayon runtime.
#[inline]
fn school(a: Ext, b: Ext) -> Ext {
    let t = |i: usize, j: usize| mul(a[i], b[j]);
    [
        add(
            t(0, 0),
            mul(NBETA, add(add(t(1, 3), t(2, 2)), t(3, 1))),
        ),
        add(add(t(0, 1), t(1, 0)), mul(NBETA, add(t(2, 3), t(3, 2)))),
        add(add(add(t(0, 2), t(1, 1)), t(2, 0)), mul(NBETA, t(3, 3))),
        add(add(add(t(0, 3), t(1, 2)), t(2, 1)), t(3, 0)),
    ]
}

fn powers(challenge: Ext) -> Weights {
    let mut power = challenge;
    std::array::from_fn(|i| {
        let value = power;
        if i + 1 < TERMS {
            power = school(power, challenge);
        }
        value
    })
}

fn prepare_direct(weights: &Weights) -> DirectPlan {
    weights.map(|[a, b, c, d]| {
        let (bb, cc, dd) = (mul(NBETA, b), mul(NBETA, c), mul(NBETA, d));
        [[a, dd, cc, bb], [b, a, dd, cc], [c, b, a, dd], [d, c, b, a]]
    })
}

#[inline(always)]
fn encode_nine(a: Ext) -> [u32; 9] {
    let e = add(a[0], a[2]);
    let o = add(a[1], a[3]);
    [a[0], a[2], e, a[1], a[3], o, add(a[0], a[1]), add(a[2], a[3]), add(e, o)]
}

#[inline(always)]
fn decode_nine(v: [u32; 9]) -> Ext {
    let q = |i: usize| {
        (
            add(v[i], mul(NBETA, v[i + 1])),
            sub(sub(v[i + 2], v[i]), v[i + 1]),
        )
    };
    let (e0, e1) = q(0);
    let (o0, o1) = q(3);
    let (s0, s1) = q(6);
    [add(e0, mul(NBETA, o1)), sub(sub(s0, e0), o0), add(e1, o0), sub(sub(s1, e1), o1)]
}

#[derive(Clone, Copy, Debug)]
enum Method {
    Schoolbook,
    Preweighted,
    DirectWide,
    SeparateNine,
    FusedNine,
    FusedWide,
    DirectWideControl,
}

const METHODS: [Method; 7] = [
    Method::Schoolbook,
    Method::Preweighted,
    Method::DirectWide,
    Method::SeparateNine,
    Method::FusedNine,
    Method::FusedWide,
    Method::DirectWideControl,
];

struct Layout<'a> {
    planes: [&'a [u32]; 4],
    offsets: [usize; FOLD],
}

impl<'a> Layout<'a> {
    fn new(input: &'a [u32], n: usize) -> Self {
        let plane = FOLD * n;
        let (p0, rest) = input.split_at(plane);
        let (p1, rest) = rest.split_at(plane);
        let (p2, p3) = rest.split_at(plane);
        Self {
            planes: [p0, p1, p2, p3],
            offsets: std::array::from_fn(|i: usize| (i.reverse_bits() >> (usize::BITS - 4)) * n),
        }
    }

    #[inline(always)]
    fn load(&self, i: usize, slot: usize) -> Ext {
        let at = self.offsets[slot] + i;
        [self.planes[0][at], self.planes[1][at], self.planes[2][at], self.planes[3][at]]
    }
}

#[inline]
fn write_outputs<F: FnMut(usize) -> Ext>(out: &mut [u32], mut f: F) {
    let n = out.len() / 4;
    let (p0, rest) = out.split_at_mut(n);
    let (p1, rest) = rest.split_at_mut(n);
    let (p2, p3) = rest.split_at_mut(n);
    for (i, (((a, b), c), d)) in p0.iter_mut().zip(p1).zip(p2).zip(p3).enumerate() {
        let [v0, v1, v2, v3] = f(i);
        *a = v0;
        *b = v1;
        *c = v2;
        *d = v3;
    }
}

#[inline(always)]
fn raw_dot4(a: Ext, b: Ext) -> u64 {
    u64::from(a[0]) * u64::from(b[0])
        + u64::from(a[1]) * u64::from(b[1])
        + u64::from(a[2]) * u64::from(b[2])
        + u64::from(a[3]) * u64::from(b[3])
}

#[inline]
fn direct_fold<const WIDE: bool>(layout: &Layout<'_>, i: usize, plan: &DirectPlan) -> Ext {
    let initial = layout.load(i, 0);
    if WIDE {
        let mut acc = [0u64; 4];
        for (j, rows) in plan.iter().enumerate() {
            let x = layout.load(i, j + 1);
            for (s, &row) in acc.iter_mut().zip(rows) {
                *s = merge_group(*s, raw_dot4(row, x));
            }
        }
        add_ext(initial, acc.map(redc))
    } else {
        let mut z = initial;
        for (j, rows) in plan.iter().enumerate() {
            let x = layout.load(i, j + 1);
            for (s, row) in z.iter_mut().zip(rows) {
                for (&a, b) in row.iter().zip(x) {
                    *s = add(*s, mul(a, b));
                }
            }
        }
        z
    }
}

#[inline]
fn nine_fold<const WIDE: bool, const SEPARATE: bool>(
    layout: &Layout<'_>,
    i: usize,
    plan: &NinePlan,
) -> Ext {
    let initial = layout.load(i, 0);
    if WIDE {
        let mut acc = [0u64; 9];
        // Four raw products per channel fit in a u64, including the final tail.
        for (block, weights) in plan.chunks(4).enumerate() {
            let mut group = [0u64; 9];
            for (j, w) in weights.iter().enumerate() {
                let x = encode_nine(layout.load(i, block * 4 + j + 1));
                for ((s, &a), b) in group.iter_mut().zip(w).zip(x) {
                    *s += u64::from(a) * u64::from(b);
                }
            }
            for (s, t) in acc.iter_mut().zip(group) {
                *s = merge_group(*s, t);
            }
        }
        add_ext(initial, decode_nine(acc.map(redc)))
    } else if SEPARATE {
        let mut z = initial;
        for (j, w) in plan.iter().enumerate() {
            let x = encode_nine(layout.load(i, j + 1));
            z = add_ext(z, decode_nine(std::array::from_fn(|k| mul(w[k], x[k]))));
        }
        z
    } else {
        let x = encode_nine(layout.load(i, 1));
        let mut acc: [u32; 9] = std::array::from_fn(|k| mul(plan[0][k], x[k]));
        for (j, w) in plan.iter().enumerate().skip(1) {
            let x = encode_nine(layout.load(i, j + 1));
            for ((s, &a), b) in acc.iter_mut().zip(w).zip(x) {
                *s = add(*s, mul(a, b));
            }
        }
        add_ext(initial, decode_nine(acc))
    }
}

fn validate_shape(input: &[u32], out: &[u32]) {
    assert_eq!(out.len() % 4, 0, "incomplete extension output");
    assert_eq!(Some(input.len()), out.len().checked_mul(FOLD), "incorrect fold shape");
}

// All inputs, challenge components and outputs use reduced Montgomery words.
// This internal kernel assumes valid input words, as does a typed HAL buffer.
// Dimensions are checked before output mutation; no input-sized conversion.
fn fold_with_weights(method: Method, weights: &Weights, input: &[u32], out: &mut [u32]) {
    validate_shape(input, out);
    if out.is_empty() {
        return;
    }
    let layout = Layout::new(input, out.len() / 4);
    match method {
        Method::Schoolbook => write_outputs(out, |i| {
            let mut z = layout.load(i, 0);
            for (j, &w) in weights.iter().enumerate() {
                z = add_ext(z, school(w, layout.load(i, j + 1)));
            }
            z
        }),
        Method::Preweighted => {
            let plan = prepare_direct(weights);
            write_outputs(out, |i| direct_fold::<false>(&layout, i, &plan));
        }
        Method::DirectWide | Method::DirectWideControl => {
            let plan = prepare_direct(weights);
            write_outputs(out, |i| direct_fold::<true>(&layout, i, &plan));
        }
        Method::SeparateNine => {
            let plan = weights.map(encode_nine);
            write_outputs(out, |i| nine_fold::<false, true>(&layout, i, &plan));
        }
        Method::FusedNine => {
            let plan = weights.map(encode_nine);
            write_outputs(out, |i| nine_fold::<false, false>(&layout, i, &plan));
        }
        Method::FusedWide => {
            let plan = weights.map(encode_nine);
            write_outputs(out, |i| nine_fold::<true, false>(&layout, i, &plan));
        }
    }
}

#[inline(never)]
fn fold_into(method: Method, challenge: Ext, input: &[u32], out: &mut [u32]) {
    fold_with_weights(method, &powers(challenge), input, out);
}

// Independent canonical coefficient oracle. It uses neither REDC nor the
// optimized encoding, wrapping-coefficient plan, nor Layout::load.
fn canonical(a: u32) -> u32 {
    (u64::from(a) * RINV % P64) as u32
}

fn oracle_encode(a: u32) -> u32 {
    (u64::from(a) * (R % P64) % P64) as u32
}

fn canonical_product(a: Ext, b: Ext) -> Ext {
    let mut z = [0u32; 4];
    for (i, a) in a.into_iter().enumerate() {
        for (j, b) in b.into_iter().enumerate() {
            let k = i + j;
            let mut t = u64::from(a) * u64::from(b) % P64;
            if k >= 4 {
                t = t * u64::from(P - 11) % P64;
            }
            z[k % 4] = ((u64::from(z[k % 4]) + t) % P64) as u32;
        }
    }
    z
}

fn oracle_powers(challenge: Ext) -> Weights {
    let g = challenge.map(canonical);
    let mut w = g;
    std::array::from_fn(|_| {
        let result = w.map(oracle_encode);
        w = canonical_product(w, g);
        result
    })
}

fn oracle_fold(weights: &Weights, input: &[u32], n: usize) -> Vec<u32> {
    let mut out = vec![0; 4 * n];
    let w = weights.map(|a| a.map(canonical));
    for i in 0..n {
        let read = |j: usize| -> Ext {
            let r = ((j & 1) << 3) | ((j & 2) << 1) | ((j & 4) >> 1) | ((j & 8) >> 3);
            std::array::from_fn(|k| canonical(input[(k * FOLD + r) * n + i]))
        };
        let mut z = read(0);
        for (j, &a) in w.iter().enumerate() {
            let b = canonical_product(a, read(j + 1));
            for (s, v) in z.iter_mut().zip(b) {
                *s = ((u64::from(*s) + u64::from(v)) % P64) as u32;
            }
        }
        for (k, v) in z.into_iter().enumerate() {
            out[k * n + i] = oracle_encode(v);
        }
    }
    out
}

fn fixture(n: usize, seed: u64) -> Vec<u32> {
    let mut state = seed;
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            oracle_encode(((state >> 32) % P64) as u32)
        })
        .collect()
}

fn challenge(seed: u64) -> Ext {
    fixture(4, seed).try_into().expect("four components")
}

fn check_weights(weights: &Weights, input: &[u32], n: usize) {
    let expected = oracle_fold(weights, input, n);
    for method in METHODS {
        let mut actual = vec![P - 1; 4 * n];
        fold_with_weights(method, weights, input, &mut actual);
        assert_eq!(actual, expected, "{method:?}, n={n}");
    }
}

fn verify_arithmetic() {
    assert_eq!(u64::from(P.wrapping_mul(M)), 1);
    assert_eq!(u128::from(R) * u128::from(R) % u128::from(P), u128::from(R2));
    assert_eq!((R % P64) * RINV % P64, 1);
    let mut values = fixture(128, 3);
    values.extend([0, 1, P - 2, P - 1]);
    for &a in &values {
        assert_eq!(encode(canonical(a)), a);
        for &b in &values {
            let expected = oracle_encode((u64::from(canonical(a)) * u64::from(canonical(b)) % P64) as u32);
            assert_eq!(mul(a, b), expected);
        }
    }
    // Extremal groups and repeated merging in the raw R^2 domain.
    let group = 4 * (P64 - 1) * (P64 - 1);
    let mut s = 0u64;
    for n in 1..=60 {
        s = merge_group(s, group);
        assert!(s < PR);
        assert_eq!(u128::from(s) % u128::from(P), (n * u128::from(group)) % u128::from(P));
    }
}

fn verify_all() {
    verify_arithmetic();
    let mut basis = 0;
    for j in 0..TERMS {
        for a in 0..4 {
            for b in 0..4 {
                let mut w = [[0; 4]; TERMS];
                let mut x = vec![0; 4 * FOLD];
                w[j][a] = ONE;
                let slot = j + 1;
                let reverse = ((slot & 1) << 3) | ((slot & 2) << 1) | ((slot & 4) >> 1) | ((slot & 8) >> 3);
                x[b * FOLD + reverse] = ONE;
                check_weights(&w, &x, 1);
                basis += 1;
            }
        }
    }
    let mut dense = 0;
    for n in [0, 1, 2, 3, 15, 16, 17, 255, 256, 257, 4096] {
        let inputs = [
            fixture(4 * FOLD * n, 10 + n as u64),
            vec![P - 1; 4 * FOLD * n],
            (0..4 * FOLD * n).map(|i| if i % 3 == 0 { P - 1 } else { 0 }).collect(),
        ];
        for g in [[0; 4], [ONE, 0, 0, 0], [P - ONE, 0, 0, 0], challenge(7), challenge(9)] {
            let w = oracle_powers(g);
            assert_eq!(powers(g), w);
            for input in &inputs {
                let expected = oracle_fold(&w, input, n);
                for method in METHODS {
                    let mut actual = vec![P - 1; 4 * n];
                    fold_into(method, g, input, &mut actual);
                    assert_eq!(actual, expected, "{method:?}, n={n}, challenge={g:?}");
                }
                dense += 1;
            }
        }
    }
    // Invalid dimensions cannot partially write an output.
    for method in METHODS {
        let mut out = [P - 1; 5];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            fold_into(method, challenge(3), &[0; 80], &mut out);
        }));
        assert!(result.is_err());
        assert_eq!(out, [P - 1; 5]);
        let mut out = [P - 1; 4];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            fold_into(method, challenge(3), &[0; 63], &mut out);
        }));
        assert!(result.is_err());
        assert_eq!(out, [P - 1; 4]);
    }
    eprintln!("verified {basis} arbitrary-weight basis pairs and {dense} challenge/layout cases across all methods");
}

fn elapsed(method: Method, g: Ext, input: &[u32], out: &mut [u32], reps: usize) -> Duration {
    let start = Instant::now();
    for _ in 0..reps {
        fold_into(black_box(method), black_box(g), black_box(input), black_box(&mut *out));
        black_box(&*out);
    }
    start.elapsed()
}

fn bench(seed: u64) {
    println!("seed,positions,method,sample,repetitions,elapsed_ns,ns_per_position");
    let g = challenge(seed.wrapping_add(1));
    for n in [16, 256, 4096, 65536] {
        let input = fixture(4 * FOLD * n, seed);
        let expected = oracle_fold(&oracle_powers(g), &input, n);
        let mut out = vec![0; 4 * n];
        let mut reps = [1; METHODS.len()];
        for (i, method) in METHODS.into_iter().enumerate() {
            fold_into(method, g, &input, &mut out);
            assert_eq!(out, expected, "{method:?}, n={n}");
            loop {
                let dt = elapsed(method, g, &input, &mut out, reps[i]);
                if dt >= Duration::from_millis(20) || reps[i] >= 65536 {
                    break;
                }
                reps[i] *= 2;
            }
        }
        // Same-source DirectWideControl is an independent measurement label,
        // not a new algorithm. Rotate the method order and retain every sample.
        for sample in 0..9 {
            for j in 0..METHODS.len() {
                let i = (sample + j) % METHODS.len();
                let dt = elapsed(METHODS[i], g, &input, &mut out, reps[i]);
                assert_eq!(out, expected, "{:?}, n={n}", METHODS[i]);
                let ns = dt.as_nanos();
                let per = ns as f64 / (reps[i] * n) as f64;
                println!("{seed},{n},{:?},{},{},{ns},{per:.6}", METHODS[i], sample + 1, reps[i]);
            }
        }
    }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    match (args.get(1).map(String::as_str), args.len()) {
        (Some("verify"), 2) => verify_all(),
        (Some("bench"), 2 | 3) => {
            let seed = args.get(2).map(|s| s.parse().expect("u64 seed")).unwrap_or(20261205);
            bench(seed);
        }
        _ => {
            eprintln!("usage: fri-fold verify | bench [seed]");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn exact_fold_contract() {
        super::verify_all();
    }
}
