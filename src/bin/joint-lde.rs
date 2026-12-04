//! Standalone native benchmark for retained-coefficient and compact LDE fusion.
//! Reduced BabyBear Montgomery words, no dependencies or proof-system changes.

use std::hint::black_box;
use std::time::{Duration, Instant};

const P: u32 = 2_013_265_921;
const P64: u64 = P as u64;
const R: u64 = 1 << 32;
const PR: u64 = P64 * R;
const R2: u32 = 1_172_168_163;
const RINV: u64 = 943_718_400;
const M: u32 = 0x8800_0001;
const ROOT: u32 = 137;

#[inline(always)]
const fn redc(t: u64) -> u32 {
    debug_assert!(t < PR);
    let q = (t as u32).wrapping_neg().wrapping_mul(M);
    let v = ((t + q as u64 * P64) >> 32) as u32;
    if v >= P { v - P } else { v }
}

#[inline]
const fn encode(a: u32) -> u32 {
    redc(a as u64 * R2 as u64)
}
const ONE: u32 = encode(1);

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

fn pow(mut a: u32, mut e: u64) -> u32 {
    let mut z = ONE;
    while e != 0 {
        if e & 1 != 0 {
            z = mul(z, a);
        }
        a = mul(a, a);
        e >>= 1;
    }
    z
}

fn root(n: usize, inverse: bool) -> u32 {
    let w = pow(encode(ROOT), (1u64 << 27) / n as u64);
    if inverse { pow(w, P64 - 2) } else { w }
}

// The table for half-width h occupies h-1..2*h-1.
fn twiddles(n: usize, inverse: bool) -> Vec<u32> {
    let mut table = Vec::with_capacity(n - 1);
    let mut h = 1;
    while h < n {
        let step = root(2 * h, inverse);
        let mut w = ONE;
        for j in 0..h {
            table.push(w);
            if j + 1 < h {
                w = mul(w, step);
            }
        }
        h *= 2;
    }
    table
}

fn rev(i: usize, n: usize) -> usize {
    if n == 1 { 0 } else { i.reverse_bits() >> (usize::BITS - n.ilog2()) }
}

fn reverse_coefficients(a: &mut [u32]) {
    for i in 0..a.len() {
        let j = rev(i, a.len());
        if i < j {
            a.swap(i, j);
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Witness,
    Coefficients,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Method {
    Radix2,
    Radix4,
    Compact,
    Diagonal,
    DiagonalCompact,
    Joint,
    Radix4Control,
    DiagonalCompactControl,
}

const WITNESS_METHODS: [Method; 8] = [
    Method::Radix2,
    Method::Radix4,
    Method::Compact,
    Method::Diagonal,
    Method::DiagonalCompact,
    Method::Joint,
    Method::Radix4Control,
    Method::DiagonalCompactControl,
];
const COEFFICIENT_METHODS: [Method; 4] = [
    Method::Radix2,
    Method::Radix4,
    Method::Compact,
    Method::Radix4Control,
];

fn methods(kind: Kind) -> &'static [Method] {
    match kind {
        Kind::Witness => &WITNESS_METHODS,
        Kind::Coefficients => &COEFFICIENT_METHODS,
    }
}

impl Method {
    fn radix2(self) -> bool {
        self == Self::Radix2
    }

    fn combined(self) -> bool {
        matches!(self, Self::Diagonal | Self::DiagonalCompact | Self::Joint | Self::DiagonalCompactControl)
    }

    fn compact(self) -> bool {
        matches!(self, Self::Compact | Self::DiagonalCompact | Self::Joint | Self::DiagonalCompactControl)
    }
}

#[inline(always)]
fn fwd2(a: u32, b: u32, w: u32) -> [u32; 2] {
    let b = mul(b, w);
    [add(a, b), sub(a, b)]
}

#[inline(always)]
fn fwd4(a: u32, b: u32, c: u32, d: u32, w: u32, v0: u32, v1: u32) -> [u32; 4] {
    let b = mul(b, w);
    let d = mul(d, w);
    let u = add(a, b);
    let v = sub(a, b);
    let s = mul(add(c, d), v0);
    let t = mul(sub(c, d), v1);
    [add(u, s), add(v, t), sub(u, s), sub(v, t)]
}

#[inline(always)]
fn fwd4_zero(a: u32, b: u32, c: u32, d: u32, i: u32) -> [u32; 4] {
    let u = add(a, b);
    let v = sub(a, b);
    let s = add(c, d);
    let t = mul(sub(c, d), i);
    [add(u, s), add(v, t), sub(u, s), sub(v, t)]
}

#[inline(always)]
fn inv4(a: u32, b: u32, c: u32, d: u32, w: u32, v0: u32, v1: u32) -> [u32; 4] {
    let u = add(a, c);
    let v = mul(sub(a, c), v0);
    let s = add(b, d);
    let t = mul(sub(b, d), v1);
    [add(u, s), mul(sub(u, s), w), add(v, t), mul(sub(v, t), w)]
}

#[inline(always)]
fn inv4_zero(a: u32, b: u32, c: u32, d: u32, i: u32) -> [u32; 4] {
    let u = add(a, c);
    let v = sub(a, c);
    let s = add(b, d);
    let t = mul(sub(b, d), i);
    [add(u, s), sub(u, s), add(v, t), sub(v, t)]
}

fn stage2(a: &mut [u32], h: usize, table: &[u32], inverse: bool) {
    let stage = &table[h - 1..2 * h - 1];
    for block in a.chunks_exact_mut(2 * h) {
        let (x, y) = block.split_at_mut(h);
        let (a0, b0) = (x[0], y[0]);
        x[0] = add(a0, b0);
        y[0] = sub(a0, b0);
        if inverse {
            for ((x, y), &w) in x[1..].iter_mut().zip(&mut y[1..]).zip(&stage[1..]) {
                let (a, b) = (*x, *y);
                *x = add(a, b);
                *y = mul(sub(a, b), w);
            }
        } else {
            for ((x, y), &w) in x[1..].iter_mut().zip(&mut y[1..]).zip(&stage[1..]) {
                let [a, b] = fwd2(*x, *y, w);
                *x = a;
                *y = b;
            }
        }
    }
}

fn stage4(a: &mut [u32], h: usize, table: &[u32], inverse: bool) {
    let small = &table[h - 1..2 * h - 1];
    let large = &table[2 * h - 1..4 * h - 1];
    let (v0, v1) = large.split_at(h);
    for block in a.chunks_exact_mut(4 * h) {
        let (ab, cd) = block.split_at_mut(2 * h);
        let (a, b) = ab.split_at_mut(h);
        let (c, d) = cd.split_at_mut(h);
        let [x, y, z, t] = if inverse {
            inv4_zero(a[0], b[0], c[0], d[0], v1[0])
        } else {
            fwd4_zero(a[0], b[0], c[0], d[0], v1[0])
        };
        a[0] = x;
        b[0] = y;
        c[0] = z;
        d[0] = t;
        let lanes = a[1..].iter_mut().zip(&mut b[1..]).zip(&mut c[1..]).zip(&mut d[1..]);
        let weights = small[1..].iter().zip(&v0[1..]).zip(&v1[1..]);
        if inverse {
            for ((((a, b), c), d), ((&w, &u), &v)) in lanes.zip(weights) {
                let [x, y, z, t] = inv4(*a, *b, *c, *d, w, u, v);
                *a = x;
                *b = y;
                *c = z;
                *d = t;
            }
        } else {
            for ((((a, b), c), d), ((&w, &u), &v)) in lanes.zip(weights) {
                let [x, y, z, t] = fwd4(*a, *b, *c, *d, w, u, v);
                *a = x;
                *b = y;
                *c = z;
                *d = t;
            }
        }
    }
}

struct Plan {
    n: usize,
    q: usize,
    terminal: usize,
    kind: Kind,
    method: Method,
    forward: Vec<u32>,
    inverse: Vec<u32>,
    diagonal: Vec<u32>,
    inv_n: u32,
}

impl Plan {
    fn new(n: usize, e: u32, g: u32, kind: Kind, method: Method) -> Self {
        assert!(n.is_power_of_two() && e <= 27 && n.ilog2() + e <= 27);
        assert!(g > 0 && g < P && methods(kind).contains(&method));
        let q = 1usize << e;
        let terminal = if n == 1 {
            1
        } else if method.radix2() || n.ilog2() % 2 == 1 {
            2
        } else {
            4
        };
        let (inverse, diagonal, inv_n) = if kind == Kind::Witness {
            let inv_n = pow(encode(n as u32), P64 - 2);
            let mut diag = vec![0; n];
            let mut value = if method.combined() { inv_n } else { ONE };
            let step = encode(g);
            for i in 0..n {
                diag[rev(i, n)] = value;
                if i + 1 < n {
                    value = mul(value, step);
                }
            }
            (twiddles(n, true), diag, inv_n)
        } else {
            (Vec::new(), Vec::new(), ONE)
        };
        Self {
            n, q, terminal, kind, method, forward: twiddles(n * q, false),
            inverse, diagonal, inv_n,
        }
    }

    fn payload(&self) -> usize {
        4 * (self.forward.len() + self.inverse.len() + self.diagonal.len())
    }

    fn inverse_prefix(&self, a: &mut [u32]) {
        let mut width = self.n;
        while width > self.terminal {
            if self.method.radix2() {
                stage2(a, width / 2, &self.inverse, true);
                width /= 2;
            } else {
                stage4(a, width / 4, &self.inverse, true);
                width /= 4;
            }
        }
    }

    #[inline]
    fn finish_inverse(&self, a: &mut [u32], diag: &[u32]) {
        let r = self.terminal;
        let mut x = match r {
            1 => [a[0], 0, 0, 0],
            2 => [add(a[0], a[1]), sub(a[0], a[1]), 0, 0],
            4 => inv4_zero(a[0], a[1], a[2], a[3], self.inverse[2]),
            _ => unreachable!(),
        };
        if self.method.combined() {
            for (v, &w) in x[..r].iter_mut().zip(diag) {
                *v = mul(*v, w);
            }
        } else if self.n != 1 {
            for v in &mut x[..r] {
                *v = mul(*v, self.inv_n);
            }
        }
        a.copy_from_slice(&x[..r]);
    }

    // Produce the first active forward block directly from r compact labels.
    // The zero lane is specialized, as in the paired-stage control.
    #[inline]
    fn first(&self, x: &[u32], out: &mut [u32]) {
        let q = self.q;
        match self.terminal {
            1 => out.fill(x[0]),
            2 => {
                let (a, b) = out.split_at_mut(q);
                a[0] = add(x[0], x[1]);
                b[0] = sub(x[0], x[1]);
                let w = &self.forward[q - 1..2 * q - 1];
                for ((a, b), &w) in a[1..].iter_mut().zip(&mut b[1..]).zip(&w[1..]) {
                    let [u, v] = fwd2(x[0], x[1], w);
                    *a = u;
                    *b = v;
                }
            }
            4 => {
                let (ab, cd) = out.split_at_mut(2 * q);
                let (a, b) = ab.split_at_mut(q);
                let (c, d) = cd.split_at_mut(q);
                let w = &self.forward[q - 1..2 * q - 1];
                let (v0, v1) = self.forward[2 * q - 1..4 * q - 1].split_at(q);
                let [u, v, s, t] = fwd4_zero(x[0], x[1], x[2], x[3], v1[0]);
                a[0] = u;
                b[0] = v;
                c[0] = s;
                d[0] = t;
                let lanes = a[1..].iter_mut().zip(&mut b[1..]).zip(&mut c[1..]).zip(&mut d[1..]);
                let tw = w[1..].iter().zip(&v0[1..]).zip(&v1[1..]);
                for ((((a, b), c), d), ((&w, &v0), &v1)) in lanes.zip(tw) {
                    let [u, v, s, t] = fwd4(x[0], x[1], x[2], x[3], w, v0, v1);
                    *a = u;
                    *b = v;
                    *c = s;
                    *d = t;
                }
            }
            _ => unreachable!(),
        }
    }

    fn forward_suffix(&self, out: &mut [u32], mut h: usize) {
        if self.method.radix2() {
            while h < out.len() {
                stage2(out, h, &self.forward, false);
                h *= 2;
            }
        } else {
            while h < out.len() {
                stage4(out, h, &self.forward, false);
                h *= 4;
            }
        }
    }

    fn evaluate(&self, coeff: &[u32], out: &mut [u32]) {
        let r = self.terminal;
        let q = self.q;
        if self.method.compact() {
            for (x, y) in coeff.chunks_exact(r).zip(out.chunks_exact_mut(r * q)) {
                self.first(x, y);
            }
            self.forward_suffix(out, r * q);
        } else {
            for (&x, y) in coeff.iter().zip(out.chunks_exact_mut(q)) {
                y.fill(x);
            }
            let mut h = q;
            if !self.method.radix2() && r == 2 {
                stage2(out, h, &self.forward, false);
                h *= 2;
            }
            self.forward_suffix(out, h);
        }
    }

    fn witness(&self, input: &[u32], coeff: &mut [u32], out: &mut [u32]) {
        coeff.copy_from_slice(input);
        self.inverse_prefix(coeff);
        let r = self.terminal;
        if self.method == Method::Joint {
            for ((a, diag), y) in coeff.chunks_exact_mut(r)
                .zip(self.diagonal.chunks_exact(r))
                .zip(out.chunks_exact_mut(r * self.q))
            {
                self.finish_inverse(a, diag);
                self.first(a, y);
            }
            self.forward_suffix(out, r * self.q);
        } else {
            for (a, diag) in coeff.chunks_exact_mut(r).zip(self.diagonal.chunks_exact(r)) {
                self.finish_inverse(a, diag);
            }
            if !self.method.combined() {
                // In the ordinary coset table degree zero is always one.
                for (a, &w) in coeff[1..].iter_mut().zip(&self.diagonal[1..]) {
                    *a = mul(*a, w);
                }
            }
            self.evaluate(coeff, out);
        }
        reverse_coefficients(coeff);
    }

    fn apply(&self, rows: usize, input: &[u32], coeff: &mut [u32], out: &mut [u32]) {
        let n = self.n;
        let big = n * self.q;
        assert_eq!(Some(input.len()), rows.checked_mul(n));
        assert_eq!(Some(out.len()), rows.checked_mul(big));
        assert_eq!(coeff.len(), if self.kind == Kind::Witness { input.len() } else { 0 });
        // Valid reduced input words are the typed field-buffer precondition.
        // All dimensions are checked before any output is mutated.
        for i in 0..rows {
            let x = &input[i * n..(i + 1) * n];
            let y = &mut out[i * big..(i + 1) * big];
            if self.kind == Kind::Witness {
                self.witness(x, &mut coeff[i * n..(i + 1) * n], y);
            } else {
                self.evaluate(x, y);
            }
        }
    }
}

// Independent canonical arithmetic and natural-order transform oracle.
fn canonical(a: u32) -> u32 {
    (u64::from(a) * RINV % P64) as u32
}
fn oracle_encode(a: u32) -> u32 {
    (u64::from(a) * (R % P64) % P64) as u32
}
fn cmul(a: u64, b: u64) -> u64 {
    a * b % P64
}
fn cpow(mut a: u64, mut e: u64) -> u64 {
    let mut z = 1;
    while e != 0 {
        if e & 1 != 0 {
            z = cmul(z, a);
        }
        a = cmul(a, a);
        e >>= 1;
    }
    z
}
fn croot(n: usize, inverse: bool) -> u64 {
    let x = cpow(u64::from(ROOT), (1u64 << 27) / n as u64);
    if inverse { cpow(x, P64 - 2) } else { x }
}
fn oracle_reverse(a: &mut [u64]) {
    let n = a.len();
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }
}
fn ctransform(a: &mut [u64], inverse: bool) {
    let n = a.len();
    if n <= 32 {
        // Direct DFT for independent small basis and boundary checks.
        let w = croot(n, inverse);
        let input = a.to_vec();
        let mut step = 1;
        for y in a.iter_mut() {
            let mut t = 1;
            let mut z = 0;
            for &x in &input {
                z = (z + cmul(x, t)) % P64;
                t = cmul(t, step);
            }
            *y = z;
            step = cmul(step, w);
        }
    } else {
        oracle_reverse(a);
        let mut h = 1;
        while h < n {
            let step = croot(2 * h, inverse);
            for block in a.chunks_exact_mut(2 * h) {
                let mut w = 1;
                for j in 0..h {
                    let u = block[j];
                    let v = cmul(block[j + h], w);
                    block[j] = (u + v) % P64;
                    block[j + h] = (u + P64 - v) % P64;
                    w = cmul(w, step);
                }
            }
            h *= 2;
        }
    }
    if inverse {
        let scale = cpow(n as u64, P64 - 2);
        for x in a {
            *x = cmul(*x, scale);
        }
    }
}
fn reference(kind: Kind, n: usize, e: u32, g: u32, input: &[u32]) -> (Vec<u32>, Vec<u32>) {
    let mut coeff = Vec::new();
    let mut out = Vec::new();
    for x in input.chunks_exact(n) {
        let mut a: Vec<_> = x.iter().map(|&x| u64::from(canonical(x))).collect();
        if kind == Kind::Witness {
            ctransform(&mut a, true);
            let mut scale = 1;
            for x in &mut a {
                *x = cmul(*x, scale);
                scale = cmul(scale, u64::from(g));
            }
            coeff.extend(a.iter().map(|&v| oracle_encode(v as u32)));
        } else {
            oracle_reverse(&mut a);
        }
        // Zero-padded natural coefficients, not replicated bit-reversed data.
        a.resize(n << e, 0);
        ctransform(&mut a, false);
        out.extend(a.into_iter().map(|v| oracle_encode(v as u32)));
    }
    (coeff, out)
}
fn fixture(n: usize, seed: u64) -> Vec<u32> {
    let mut state = seed;
    (0..n).map(|_| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        oracle_encode(((state >> 32) % P64) as u32)
    }).collect()
}

fn verify_case(n: usize, e: u32, g: u32, input: &[u32]) {
    for kind in [Kind::Witness, Kind::Coefficients] {
        let expected = reference(kind, n, e, g, input);
        for &method in methods(kind) {
            let p = Plan::new(n, e, g, kind, method);
            let mut c = vec![P - 1; expected.0.len()];
            let mut y = vec![P - 1; expected.1.len()];
            p.apply(input.len() / n, input, &mut c, &mut y);
            assert_eq!(c, expected.0, "{kind:?} {method:?} n={n} e={e}: coeff");
            assert_eq!(y, expected.1, "{kind:?} {method:?} n={n} e={e}: evaluations");
        }
    }
}
fn verify() {
    assert_eq!(pow(encode(ROOT), 1 << 27), ONE);
    assert_eq!(pow(encode(ROOT), 1 << 26), encode(P - 1));
    assert_eq!(P.wrapping_mul(M), 1);
    assert_eq!((R % P64) * RINV % P64, 1);
    let mut basis = 0;
    let mut dense = 0;
    for n in [1, 2, 4, 8, 16, 32, 64] {
        for e in 0..=3 {
            for g in [1, 3] {
                if n <= 8 {
                    for i in 0..n {
                        let mut x = vec![0; n];
                        x[i] = ONE;
                        verify_case(n, e, g, &x);
                        basis += 1;
                    }
                }
                for x in [
                    fixture(3 * n, 7),
                    vec![P - 1; 3 * n],
                    (0..3 * n).map(|i| if i % 2 == 0 { P - 1 } else { 0 }).collect(),
                ] {
                    verify_case(n, e, g, &x);
                    dense += 1;
                }
            }
        }
    }
    for n in [4096, 8192, 65536] {
        verify_case(n, 2, 3, &fixture(n, 13));
        dense += 1;
    }
    eprintln!("verified {basis} basis cases and {dense} dense/boundary batches across both contracts");
}

#[derive(Clone, Copy)]
struct Case {
    kind: Kind,
    n: usize,
    rows: usize,
}
const CASES: [Case; 5] = [
    Case { kind: Kind::Witness, n: 65536, rows: 1 },
    Case { kind: Kind::Witness, n: 65536, rows: 2 },
    Case { kind: Kind::Coefficients, n: 65536, rows: 4 },
    Case { kind: Kind::Coefficients, n: 65536, rows: 16 },
    Case { kind: Kind::Coefficients, n: 4096, rows: 4 },
];

fn execute(case: Case, method: Method, plan: Option<&Plan>, input: &[u32], c: &mut [u32], y: &mut [u32]) {
    if let Some(plan) = plan {
        plan.apply(case.rows, input, c, y);
    } else {
        Plan::new(case.n, 2, 3, case.kind, method).apply(case.rows, input, c, y);
    }
}
fn elapsed(case: Case, method: Method, plan: Option<&Plan>, input: &[u32], c: &mut [u32], y: &mut [u32], reps: usize) -> Duration {
    let start = Instant::now();
    for _ in 0..reps {
        execute(black_box(case), black_box(method), black_box(plan), black_box(input), black_box(&mut *c), black_box(&mut *y));
        black_box((&*c, &*y));
    }
    start.elapsed()
}
fn bench(seed: u64) {
    println!("seed,kind,n,rows,mode,method,plan_payload_bytes,sample,repetitions,elapsed_ns,ns_per_call");
    for case in CASES {
        let input = fixture(case.n * case.rows, seed);
        let expected = reference(case.kind, case.n, 2, 3, &input);
        let mut c = vec![0; expected.0.len()];
        let mut y = vec![0; expected.1.len()];
        let methods = methods(case.kind);
        for fresh in [false, true] {
            let mut reps = vec![1; methods.len()];
            let mut payload = vec![0; methods.len()];
            for (i, &method) in methods.iter().enumerate() {
                let p = Plan::new(case.n, 2, 3, case.kind, method);
                payload[i] = p.payload();
                let plan = if fresh { drop(p); None } else { Some(p) };
                execute(case, method, plan.as_ref(), &input, &mut c, &mut y);
                assert_eq!(c, expected.0);
                assert_eq!(y, expected.1);
                loop {
                    let dt = elapsed(case, method, plan.as_ref(), &input, &mut c, &mut y, reps[i]);
                    if dt >= Duration::from_millis(20) || reps[i] >= 4096 {
                        break;
                    }
                    reps[i] *= 2;
                }
            }
            for sample in 0..9 {
                for j in 0..methods.len() {
                    let i = (sample + j) % methods.len();
                    let method = methods[i];
                    // One candidate plan at a time. Fresh runs keep no warm plan
                    // alive. Reused runs prepare and warm before starting the clock.
                    let plan = if fresh { None } else { Some(Plan::new(case.n, 2, 3, case.kind, method)) };
                    execute(case, method, plan.as_ref(), &input, &mut c, &mut y);
                    let dt = elapsed(case, method, plan.as_ref(), &input, &mut c, &mut y, reps[i]);
                    assert_eq!(c, expected.0, "{method:?}: coeff");
                    assert_eq!(y, expected.1, "{method:?}: evaluations");
                    let mode = if fresh { "fresh" } else { "reused" };
                    let ns = dt.as_nanos();
                    let per = ns as f64 / reps[i] as f64;
                    println!("{seed},{:?},{},{},{mode},{method:?},{},{},{},{ns},{per:.3}",
                        case.kind, case.n, case.rows, payload[i], sample + 1, reps[i]);
                }
            }
        }
    }
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    match (args.get(1).map(String::as_str), args.len()) {
        (Some("verify"), 2) => verify(),
        (Some("bench"), 2 | 3) => bench(args.get(2).map(|s| s.parse().expect("u64 seed")).unwrap_or(20261205)),
        _ => {
            eprintln!("usage: joint-lde verify | bench [seed]");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_contracts() {
        verify();
    }
    #[test]
    fn rejects_invalid_dimensions_before_mutation() {
        for kind in [Kind::Witness, Kind::Coefficients] {
            for &method in methods(kind) {
                let p = Plan::new(4, 2, 3, kind, method);
                let mut c = vec![P - 1; if kind == Kind::Witness { 4 } else { 0 }];
                let old = c.clone();
                let mut y = vec![P - 1; 16];
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    p.apply(1, &[0; 3], &mut c, &mut y);
                }));
                assert!(r.is_err());
                assert_eq!(c, old);
                assert_eq!(y, vec![P - 1; 16]);
            }
        }
    }
}
