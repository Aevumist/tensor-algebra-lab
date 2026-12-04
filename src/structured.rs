//! Exact tensor-coordinate kernels; preserve the canonical base-five output.
use super::{add, dot_lazy, mul, P64};

#[derive(Clone, Copy)]
struct Outer { x: usize, y: usize, z: usize }
#[derive(Clone, Copy)]
struct Offset { x: usize, y: usize }
struct Sector {
    outer: Vec<Outer>,
    inner: Vec<Offset>,
    y0: usize,
    z0: usize,
}
pub(super) struct Plan {
    k: usize,
    sectors: Vec<Sector>,
}
impl Plan {
    pub(super) fn new(k: usize) -> Self {
        assert!((1..=8).contains(&k));
        let mut sectors = Vec::with_capacity(1 << k);
        for mask in 0..1usize << k {
            let m = mask.count_ones() as usize;
            let mut outer = Vec::with_capacity(1 << (k - m));
            let mut inner = Vec::with_capacity(1 << m);
            outer.push(Outer { x: 0, y: 0, z: 0 });
            inner.push(Offset { x: 0, y: 0 });
            let (mut y0, mut z0) = (0, 0);
            for t in 0..k {
                let (sx, sy, sz) = (1usize << t, 1usize << (2*t), 5usize.pow(t as u32));
                if (mask >> t) & 1 == 1 {
                    y0 += sy;
                    z0 += 2*sz;
                    let n = inner.len();
                    for i in 0..n {
                        let p = inner[i];
                        inner.push(Offset { x: p.x+sx, y: p.y+sy });
                    }
                } else {
                    let n = outer.len();
                    for i in 0..n {
                        let p = outer[i];
                        outer.push(Outer { x: p.x+sx, y: p.y+3*sy, z: p.z+sz });
                    }
                }
            }
            sectors.push(Sector { outer, inner, y0, z0 });
        }
        Self { k, sectors }
    }

    pub(super) fn compute(&self, x: &[u32], y: &[u32]) -> Vec<u32> {
        assert_eq!(x.len(), 1 << self.k);
        assert_eq!(y.len(), 4usize.pow(self.k as u32));
        let mut out = vec![0; 5usize.pow(self.k as u32)];
        let mut a = Vec::with_capacity(x.len());
        let mut bt = Vec::with_capacity(x.len());
        for g in &self.sectors {
            a.clear();
            bt.clear();
            let h = g.inner.len();
            for o in &g.outer {
                for s in &g.inner {
                    a.push(x[o.x+s.x]);
                    bt.push(y[g.y0+o.y+s.y]);
                }
            }
            for (i, o) in g.outer.iter().enumerate() {
                let aa = &a[i*h..(i+1)*h];
                let row = g.z0+o.z;
                for (j, q) in g.outer.iter().enumerate() {
                    let bb = &bt[j*h..(j+1)*h];
                    out[row+3*q.z] = dot_lazy(aa, bb);
                }
            }
        }
        out
    }
}

// Evaluate the complete map in canonical output order, with no sector plan.
// The prefix offsets describe only the middle digits already encountered.
// At a leaf, both x coordinates and all four y coordinates are contiguous.
pub(super) fn streaming(k: usize, x: &[u32], y: &[u32]) -> Vec<u32> {
    assert!((1..=8).contains(&k));
    assert_eq!(x.len(), 1 << k);
    assert_eq!(y.len(), 4usize.pow(k as u32));
    let mut out = vec![0; 5usize.pow(k as u32)];
    let mut offsets = [Offset { x: 0, y: 0 }; 128];
    walk(k-1, x, y, 0, 0, &mut offsets, 1, &mut out);
    out
}

fn walk(
    t: usize, x: &[u32], y: &[u32], x0: usize, y0: usize,
    offsets: &mut [Offset], len: usize, out: &mut [u32],
) {
    if t == 0 {
        leaf(x, y, x0, y0, &offsets[..len], out);
        return;
    }
    let (a, b, c) = (1usize << t, 1usize << (2*t), out.len()/5);
    let (z0, rest) = out.split_at_mut(c);
    let (z1, rest) = rest.split_at_mut(c);
    let (z2, rest) = rest.split_at_mut(c);
    let (z3, z4) = rest.split_at_mut(c);
    walk(t-1, x, y, x0, y0, offsets, len, z0);
    walk(t-1, x, y, x0+a, y0, offsets, len, z1);
    for i in 0..len {
        let p = offsets[i];
        offsets[i+len] = Offset { x: p.x+a, y: p.y+b };
    }
    walk(t-1, x, y, x0, y0+b, offsets, 2*len, z2);
    walk(t-1, x, y, x0, y0+3*b, offsets, len, z3);
    walk(t-1, x, y, x0+a, y0+3*b, offsets, len, z4);
}

#[inline]
fn leaf(x: &[u32], y: &[u32], x0: usize, y0: usize, offsets: &[Offset], out: &mut [u32]) {
    // Every leaf produces five consecutive coefficients, using six products per offset.
    // A separate accumulator for each middle product permits four-term chunks.
    // For a single offset the middle products can share one reduction.
    if offsets.len() == 1 {
        let q = offsets[0];
        let a = x0+q.x;
        let b = y0+q.y;
        let (u,v) = (x[a],x[a+1]);
        let (l,m,n,r) = (y[b],y[b+1],y[b+2],y[b+3]);
        out[0] = mul(u,l);
        out[1] = mul(v,l);
        out[2] = ((u64::from(u)*u64::from(m)+u64::from(v)*u64::from(n))%P64) as u32;
        out[3] = mul(u,r);
        out[4] = mul(v,r);
        return;
    }
    if offsets.len() == 2 {
        let mut acc = [0u64; 5];
        for q in offsets {
            let a = x0+q.x; let b = y0+q.y;
            let (u,v) = (u64::from(x[a]),u64::from(x[a+1]));
            let (l,m,n,r) = (u64::from(y[b]),u64::from(y[b+1]),u64::from(y[b+2]),u64::from(y[b+3]));
            acc[0] += u*l; acc[1] += v*l;
            acc[2] += u*m+v*n;
            acc[3] += u*r; acc[4] += v*r;
        }
        for (o,a) in out.iter_mut().zip(acc) { *o = (a%P64) as u32; }
        return;
    }
    let (mut c0,mut c1,mut c2,mut c3,mut c4,mut c5) = (0u64,0u64,0u64,0u64,0u64,0u64);
    for chunk in offsets.chunks(4) {
        for q in chunk {
            let a = x0+q.x; let b = y0+q.y;
            let (u,v) = (u64::from(x[a]),u64::from(x[a+1]));
            let (l,m,n,r) = (u64::from(y[b]),u64::from(y[b+1]),u64::from(y[b+2]),u64::from(y[b+3]));
            c0 += u*l; c1 += v*l; c2 += u*m; c3 += v*n; c4 += u*r; c5 += v*r;
        }
        c0 %= P64; c1 %= P64; c2 %= P64; c3 %= P64; c4 %= P64; c5 %= P64;
    }
    out[0]=c0 as u32; out[1]=c1 as u32; out[2]=add(c2 as u32,c3 as u32); out[3]=c4 as u32; out[4]=c5 as u32;
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn boundary_and_order() {
        for k in 1..=8 {
            let x = vec![crate::P-1; 1 << k];
            let y = vec![crate::P-1; 4usize.pow(k as u32)];
            let got = streaming(k,&x,&y);
            // In this case every surviving product equals 1, so each
            // coordinate equals 2^(number of middle digits).
            for (i,&v) in got.iter().enumerate() {
                let mut q=i; let mut m=0;
                for _ in 0..k { if q%5==2 {m+=1;} q/=5; }
                assert_eq!(v,1u32 << m);
            }
            assert_eq!(got, Plan::new(k).compute(&x,&y));
        }
    }
}
