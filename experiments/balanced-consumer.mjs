// Exact synthetic BabyBear arithmetic; no dependencies or timing claims.
function experiment() {
  const P=2013265921n, B=P-11n, mod=x=>((x%P)+P)%P;
  const fail=m=>{throw new Error(m)};
  const eq=(a,b,m)=>{if(a.length!==b.length||a.some((v,i)=>v!==b[i]))fail(m)};
  const zero=n=>Array(n).fill(0n), prod=a=>a.reduce((x,y)=>x*y,1);
  const ct=()=>({add:0,constant_mul:0,products:0,wide_add:0,reductions:0});
  function add(a,b,c){c.add++;return mod(a+b)}
  function sub(a,b,c){c.add++;return mod(a-b)}
  function scale(a,b,c){if(b===0n)return 0n;if(b===1n)return a;c.constant_mul++;return mod(a*b)}
  function mul(a,b,c){c.products++;return mod(a*b)}
  const logical=c=>c.add+c.constant_mul+c.products;
  function power(a,e){let r=1n;while(e>0n){if(e&1n)r=mod(r*a);a=mod(a*a);e>>=1n}return r}
  const tr=M=>M[0].map((_,i)=>M.map(r=>r[i]));
  function inverse(M){let n=M.length,A=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>i===j?1n:0n)]);
    for(let i=0;i<n;i++){let j=i;while(j<n&&!A[j][i])j++;if(j===n)fail("singular interpolation");
      [A[i],A[j]]=[A[j],A[i]];let v=power(A[i][i],P-2n);A[i]=A[i].map(x=>mod(x*v));
      for(let j=0;j<n;j++)if(j!==i){let v=A[j][i];A[j]=A[j].map((x,k)=>mod(x-v*A[i][k]))}
    }return A.map(r=>r.slice(n))}
  const nodes=[0n,1n,P-1n,2n,null];
  const ev=n=>nodes.map(t=>Array.from({length:n},(_,i)=>t===null?(i===n-1?1n:0n):power(t,BigInt(i))));
  const E=ev(2),F=ev(4),D=inverse(ev(5)),Ft=tr(F),Dt=tr(D);
  // Check the local primal and transposed source tensors, before using tensor powers.
  let local=0;
  for(let x=0;x<2;x++)for(let y=0;y<4;y++)for(let z=0;z<5;z++){
    let s=0n;for(let t=0;t<5;t++)s=mod(s+E[t][x]*F[t][y]*D[z][t]);
    if(s!==(z===x+y?1n:0n))fail("local polynomial product");local++;
  }
  function digit(i,dims){let a=Array(dims.length);for(let k=dims.length-1;k>=0;k--){a[k]=i%dims[k];i=Math.floor(i/dims[k])}return a}
  function grade(a,d,input){let s=0;for(let i=0;i<a.length;i++){
    const primal=i<d, yRole=input===primal;
    const middle=yRole?(a[i]===1||a[i]===2):a[i]===2;
    s+=(primal?1:-1)*Number(middle);
  }return s}
  const maskFor=(dims,d,input)=>Uint8Array.from({length:prod(dims)},(_,i)=>Number(grade(digit(i,dims),d,input)===0));
  function transform(v,mask,dims,mats,c,finalMask){
    dims=[...dims];for(let axis=0;axis<dims.length;axis++){
      const M=mats[axis],n=dims[axis],m=M.length,s=prod(dims.slice(axis+1)),groups=v.length/(n*s),w=zero(groups*m*s),wm=new Uint8Array(w.length);
      for(let g=0;g<groups;g++)for(let j=0;j<m;j++)for(let h=0;h<s;h++){
        const oi=(g*m+j)*s+h;if(axis===dims.length-1&&finalMask&&!finalMask[oi])continue;
        let sum=0n,live=false;for(let t=0;t<n;t++){let ii=(g*n+t)*s+h;
          if(!mask[ii]||M[j][t]===0n)continue;
          const term=scale(v[ii],M[j][t],c);sum=live?add(sum,term,c):term;live=true;
        }w[oi]=sum;wm[oi]=Number(live);
      }
      v=w;mask=wm;dims[axis]=m;
    }return [v,mask];
  }
  function dims(d){return [Array(2*d).fill(2),[...Array(d).fill(4),...Array(d).fill(5)],[...Array(d).fill(5),...Array(d).fill(4)]]}
  function packing(d,x,y,ym,zm){
    const [xd,yd,zd]=dims(d),xc=ct(),yc=ct(),pc=ct(),zc=ct();
    const [xx,xm]=transform(x,new Uint8Array(x.length).fill(1),xd,xd.map(()=>E),xc);
    const [yy,mm]=transform(y,ym,yd,yd.map((_,i)=>i<d?F:Dt),yc);
    const v=zero(xx.length),vm=new Uint8Array(v.length);
    for(let i=0;i<v.length;i++)if(xm[i]&&mm[i]){v[i]=mul(xx[i],yy[i],pc);vm[i]=1}
    const [z]=transform(v,vm,xd.map(()=>5),zd.map((_,i)=>i<d?D:Ft),zc,zm);
    return {z,ledger:{encode_x:xc,encode_y:yc,point:pc,decode:zc,total:logical(xc)+logical(yc)+logical(pc)+logical(zc)}};
  }
  // Independent matched-sector oracle, enumerating only locally retained monomials.
  function direct(d,x,y,ym,zm){const [xd,yd,zd]=dims(d),z=zero(prod(zd)),seen=new Uint8Array(z.length),c=ct();
    for(let yi=0;yi<y.length;yi++)if(ym[yi]){
      const a=digit(yi,yd);
      function rec(i,xi,zi){
        if(i===a.length){if(!zm[zi])fail("grade oracle");let term=mul(x[xi],y[yi],c);z[zi]=seen[zi]?add(z[zi],term,c):term;seen[zi]=1;return}
        const primal=i<d;
        for(let u=0;u<2;u++){
          const v=primal?a[i]+u:a[i]-u;
          if(v<0||v>=zd[i])continue;
          const midIn=primal?(a[i]===1||a[i]===2):a[i]===2;
          const midOut=primal?v===2:(v===1||v===2);
          if(midIn===midOut)rec(i+1,xi*2+u,zi*zd[i]+v);
        }
      }rec(0,0,0);
    }return {z,c,q:seen.reduce((a,b)=>a+b,0)};
  }
  let rng=7n;function rand(){rng=(rng*6364136223846793005n+1442695040888963407n)&((1n<<64n)-1n);return rng%P}
  const balanced=[];let balancedBasis=0,balancedDense=0;
  for(let d=1;d<=4;d++){
    const [xd,yd,zd]=dims(d),ym=maskFor(yd,d,true),zm=maskFor(zd,d,false);
    function check(x,y){let p=packing(d,x,y,ym,zm),q=direct(d,x,y,ym,zm);eq(p.z,q.z,"balanced "+d);return {p,q}}
    if(d===1)for(let i=0;i<prod(xd);i++)for(let j=0;j<ym.length;j++)if(ym[j]){
      let x=zero(prod(xd)),y=zero(ym.length);x[i]=1n;y[j]=1n;check(x,y);balancedBasis++}
    let x=Array.from({length:prod(xd)},rand),y=Array.from({length:ym.length},(_,i)=>ym[i]?rand():0n);
    let {p,q}=check(x,y);balancedDense++;
    if(d<=3){check(x.map((_,i)=>i%2?P-1n:0n),y.map((_,i)=>ym[i]&&i%3?P-1n:0n));balancedDense++}
    const row={d,independent_x:x.length,retained_y:ym.reduce((a,b)=>a+b,0),retained_z:q.q,source_rank_budget:25**d,direct_products:q.c.products,direct_logical:logical(q.c),packing:p.ledger};
    balanced.push(row);
  }
  // FRI-style fold: first weight is one, remaining weights are shared.
  function oracle(a,b){const z=zero(4);for(let i=0;i<4;i++)for(let j=0;j<4;j++){let t=i+j;z[t%4]=mod(z[t%4]+a[i]*b[j]*(t>=4?B:1n))}return z}
  function foldOracle(w,x){let z=[...x[0]];for(let j=1;j<x.length;j++){let v=oracle(w[j],x[j]);z=z.map((a,i)=>mod(a+v[i]))}return z}
  function encode(a,c){let e=add(a[0],a[2],c),o=add(a[1],a[3],c);return [a[0],a[2],e,a[1],a[3],o,add(a[0],a[1],c),add(a[2],a[3],c),add(e,o,c)]}
  function decode(v,c){
    const q=i=>[add(v[i],scale(v[i+1],B,c),c),sub(sub(v[i+2],v[i],c),v[i+1],c)];
    let e=q(0),o=q(3),s=q(6);
    return [add(e[0],scale(o[1],B,c),c),sub(sub(s[0],e[0],c),o[0],c),add(e[1],o[0],c),sub(sub(s[1],e[1],c),o[1],c)];
  }
  function plan(w,kind,c){return w.slice(1).map(a=>{
    if(kind==="nine")return encode(a,c);
    const b1=scale(a[1],B,c),b2=scale(a[2],B,c),b3=scale(a[3],B,c);
    return [[a[0],b3,b2,b1],[a[1],a[0],b3,b2],[a[2],a[1],a[0],b3],[a[3],a[2],a[1],a[0]]];
  })}
  const MAX=(1n<<64n)-1n;
  if(4n*(P-1n)**2n+(P-1n)>MAX)fail("lazy bound");
  function wide(a,b,s,c){c.products++;c.wide_add++;s+=a*b;if(s>MAX)fail("wide overflow");return s}
  function red(x,c){c.reductions++;return x%P}
  function fold(w,x,kind,lazy=false){
    const pre=ct(),c=ct(),p=plan(w,kind==="direct"?"direct":"nine",pre);
    if(x.length===1)return {z:[...x[0]],pre,c};
    if(kind==="direct"){
      let z=[...x[0]];
      for(let j=0;j<p.length;j++)for(let r=0;r<4;r++){
        if(lazy){let t=z[r];for(let i=0;i<4;i++)t=wide(p[j][r][i],x[j+1][i],t,c);z[r]=red(t,c)}
        else for(let i=0;i<4;i++)z[r]=add(z[r],mul(p[j][r][i],x[j+1][i],c),c);
      }return {z,pre,c};
    }
    if(kind==="separate"){
      let z=[...x[0]];for(let j=0;j<p.length;j++){let v=encode(x[j+1],c).map((a,i)=>mul(a,p[j][i],c));let u=decode(v,c);z=z.map((a,i)=>add(a,u[i],c))}
      return {z,pre,c};
    }
    let v=zero(9);
    for(let j=0;j<p.length;j++){
      let e=encode(x[j+1],c);for(let i=0;i<9;i++){
        if(lazy){v[i]=wide(e[i],p[j][i],v[i],c);if(j%4===3||j===p.length-1)v[i]=red(v[i],c)}
        else{let t=mul(e[i],p[j][i],c);v[i]=j?add(v[i],t,c):t}
      }
    }
    let z=decode(v,c).map((a,i)=>add(a,x[0][i],c));return {z,pre,c};
  }
  const one=[1n,0n,0n,0n],basis=i=>Array.from({length:4},(_,j)=>i===j?1n:0n);
  function verifyFold(w,x){const z=foldOracle(w,x);
    for(let [kind,lazy] of [["direct",false],["direct",true],["separate",false],["fused",false],["fused",true]])eq(fold(w,x,kind,lazy).z,z,"fold "+kind+" "+lazy);
  }
  let foldBasis=0,foldDense=0,adjointChecks=0;
  for(let j=1;j<16;j++)for(let a=0;a<4;a++)for(let b=0;b<4;b++){
    let w=Array.from({length:16},()=>zero(4)),x=Array.from({length:16},()=>zero(4));w[0]=one;w[j]=basis(a);x[j]=basis(b);verifyFold(w,x);foldBasis++;
  }
  for(let n of [1,2,4,8,16,32])for(let t=0;t<6;t++){
    let g=t===0?zero(4):t===1?one:t===2?[P-1n,0n,0n,0n]:Array.from({length:4},rand),w=[one];
    for(let j=1;j<n;j++)w.push(oracle(w[j-1],g));
    let x=Array.from({length:n},()=>Array.from({length:4},rand));if(t===4)x=x.map(a=>a.map((_,i)=>i%2?0n:P-1n));
    verifyFold(w,x);foldDense++;
    if(n>1){
      let a=Array.from({length:4},rand),b=Array.from({length:4},rand),v=Array.from({length:4},rand);
      const dot=(x,y)=>mod(x.reduce((s,t,i)=>s+t*y[i],0n));
      const dt=Array.from({length:9},(_,i)=>dot(decode(Array.from({length:9},(_,j)=>i===j?1n:0n),ct()),v));
      const p=encode(a,ct()).map((x,i)=>mod(x*dt[i]));
      const adj=Array.from({length:4},(_,i)=>dot(encode(basis(i),ct()),p));
      if(dot(oracle(a,b),v)!==dot(b,adj))fail("adjoint");adjointChecks++;
    }
  }
  // Match the actual four-component-plane, bit-reversed fold layout.
  const n=17,weights=[one],g=Array.from({length:4},rand);for(let j=1;j<16;j++)weights.push(oracle(weights[j-1],g));
  const plane=Array.from({length:4*16*n},rand),rev=j=>((j&1)<<3)|((j&2)<<1)|((j&4)>>1)|((j&8)>>3);
  for(let i=0;i<n;i++)verifyFold(weights,Array.from({length:16},(_,j)=>Array.from({length:4},(_,k)=>plane[k*16*n+rev(j)*n+i])));
  const x=Array.from({length:16},()=>Array.from({length:4},rand)),foldLedger={};
  for(let [key,kind,lazy] of [["preweighted","direct",false],["preweighted_lazy","direct",true],["separate_nine","separate",false],["fused_nine","fused",false],["fused_nine_lazy","fused",true]]){
    let r=fold(weights,x,kind,lazy);foldLedger[key]={prepare:r.pre,per_output:r.c,logical:lazy?null:logical(r.c)};
  }
  return {schema:"balanced-consumer-v1",field:Number(P),checks:{local_coefficients:local,balanced_basis:balancedBasis,balanced_dense_boundary:balancedDense,fold_basis:foldBasis,fold_dense_boundary:foldDense,fold_layout_positions:n,adjoint:adjointChecks},balanced,fold:{nonunit_slots:15,ledger:foldLedger,lazy_bound:String(4n*(P-1n)**2n+(P-1n))}};
}
console.log(JSON.stringify(experiment(), null, 2));
