/* Exact finite-field AIR feature certificates. Source formulas are manually transcribed; see report. */
function study() {
  const p=2130706433n, mod=x=>(x%p+p)%p, ck=(b,s)=>{if(!b)throw Error(s)};
  const pow=(a,n)=>{let r=1n;for(;n;n>>=1n,a=mod(a*a))if(n&1n)r=mod(r*a);return r};
  const inv=a=>{ck(a!==0n,"zero inversion");return pow(a,p-2n)};
  const mon=k=>k===""?[]:k.split(",").map(Number);
  const term=(k,c)=>{c=mod(c);return new Map(c?[[k,c]]:[])};
  const one=term("",1n),zero=()=>new Map(),v=i=>term(String(i),1n);
  const add=(a,b)=>{let c=new Map(a);for(const [k,t] of b){let u=mod((c.get(k)||0n)+t);if(u)c.set(k,u);else c.delete(k)}return c};
  const scale=(a,c)=>new Map([...a].map(([k,x])=>[k,mod(x*c)]).filter(([k,x])=>x!==0n));
  const sub=(a,b)=>add(a,scale(b,-1n));
  const mul=(a,b)=>{let c=zero();for(const [k,x] of a)for(const [l,y] of b){let m=[...mon(k),...mon(l)].sort((a,b)=>a-b).join(",");let t=mod((c.get(m)||0n)+x*y);if(t)c.set(m,t);else c.delete(m)}return c};
  const sum=xs=>xs.reduce(add,zero()), eq=(a,b)=>sub(a,b).size===0;
  const bool=a=>mul(a,sub(a,one)), degree=a=>Math.max(0,...[...a.keys()].map(k=>mon(k).length));
  const evalp=(a,x)=>{let s=0n;for(const [k,c] of a){let t=c;for(const i of mon(k))t=mod(t*x[i]);s=mod(s+t)}return s};
  const vecMul=(a,b)=>{let t=Array.from({length:9},zero);for(let i=0;i<5;i++)for(let j=0;j<5;j++)t[i+j]=add(t[i+j],mul(a[i],b[j]));for(let i=8;i>=5;i--){t[i-5]=add(t[i-5],t[i]);t[i-3]=sub(t[i-3],t[i])}return t.slice(0,5)};
  const filter=(a,ds)=>new Map([...a].filter(([k])=>ds.includes(mon(k).length)));
  function model(name) {
    if(name==="Select"){
      // Logical order: bit,in1,in2,out1,out2; is_real,5 addresses,2 multiplicities.
      let [b,a,c,o,q]=[0,1,2,3,4].map(v);
      return {name,width:13,main:5,prep:8,assertions:[sub(o,add(mul(b,c),mul(sub(one,b),a))),sub(q,add(mul(b,a),mul(sub(one,b),c)))],lookups:5};
    }
    if(name==="BaseAlu"||name==="ExtAlu"){
      const d=name==="BaseAlu"?1:5, main=4*3*d, prep=40, assertions=[];
      for(let s=0;s<4;s++){
        const o=Array.from({length:d},(_,k)=>v(s*3*d+k)), a=Array.from({length:d},(_,k)=>v(s*3*d+d+k)), b=Array.from({length:d},(_,k)=>v(s*3*d+2*d+k));
        // Logical order within preprocessed slot: addresses(3),add,sub,mul,div,active,soundness,mult.
        const [ga,gs,gm,gd,da,ds]=Array.from({length:6},(_,j)=>v(main+10*s+3+j));
        const real=sum([ga,gs,gm,gd]), gate=add(da,ds);
        assertions.push(bool(real));
        const ab=d===1?[mul(a[0],b[0])]:vecMul(a,b), bo=d===1?[mul(b[0],o[0])]:vecMul(b,o);
        for(let k=0;k<d;k++)assertions.push(mul(ga,sub(add(a[k],b[k]),o[k])));
        for(let k=0;k<d;k++)assertions.push(mul(gs,sub(a[k],add(b[k],o[k]))));
        for(let k=0;k<d;k++)assertions.push(mul(gm,sub(o[k],ab[k])));
        // BaseAlu uses in2*out == in1, ExtAlu uses in1 == in2*out.
        for(let k=0;k<d;k++)assertions.push(mul(gate,d===1?sub(bo[k],a[k]):sub(a[k],bo[k])));
      }
      return {name,width:main+prep,main,prep,assertions,lookups:12};
    }
    if(name==="Ext2Felt")return {name,width:17,main:5,prep:12,assertions:[],lookups:6};
    if(name==="MemoryVar")return {name,width:14,main:10,prep:4,assertions:[],lookups:2};
    throw Error(name);
  }
  function rref(rows,n){
    const basis=[],pivots=[];
    for(let row of rows){row=row.slice();for(let k=0;k<basis.length;k++){const j=pivots[k],c=row[j];if(c)for(let i=j;i<n;i++)row[i]=mod(row[i]-c*basis[k][i])}
      const j=row.findIndex(x=>x!==0n);if(j<0)continue;
      const c=inv(row[j]);for(let i=j;i<n;i++)row[i]=mod(row[i]*c);
      for(let k=0;k<basis.length;k++){const f=basis[k][j];if(f)for(let i=j;i<n;i++)basis[k][i]=mod(basis[k][i]-f*row[i])}
      // Insert in pivot order; row already reduced by all previous pivots.
      let at=pivots.findIndex(k=>k>j);if(at<0)at=pivots.length;basis.splice(at,0,row);pivots.splice(at,0,j);
    }
    return {basis,pivots};
  }
  function rowsOf(polys,n){
    const rows=[];
    for(const a of polys){const map=new Map();
      for(const [key,c] of a){const m=mon(key);for(let j=0;j<m.length;j++){const i=m[j],k=m.filter((_,t)=>t!==j).join(",");if(!map.has(k))map.set(k,Array(n).fill(0n));let r=map.get(k);r[i]=mod(r[i]+c)}}
      rows.push(...map.values());
    }return rows;
  }
  function subPoly(a,xs){let b=zero();for(const [k,c] of a){let t=term("",c);for(const i of mon(k))t=mul(t,xs[i]);b=add(b,t)}return b}
  function certificate(polys,n){
    const {basis,pivots}=rref(rowsOf(polys,n),n);
    const x=Array.from({length:n},zero);for(let i=0;i<pivots.length;i++)x[pivots[i]]=v(i);
    const y=basis.map(row=>new Map(row.flatMap((c,i)=>c?[[String(i),c]]:[])));
    let checks=0;for(const a of polys){const b=subPoly(a,x);ck(eq(a,subPoly(b,y)),"symbolic reconstruction");checks++}
    return {rank:basis.length,checks,basis:basis.map(row=>row.flatMap((c,i)=>c?[[i,Number(c)]]:[])),pivots};
  }
  let st=0x1c0ffee123456789n;
  function rnd(){st^=st<<13n;st^=st>>7n;st^=st<<17n;st&=(1n<<64n)-1n;return st%p}
  const names=["Select","BaseAlu","ExtAlu","Ext2Felt","MemoryVar"], models=names.map(model);
  const reports=[];
  for(const m of models){
    const groups={all:m.assertions,nonlinear:m.assertions.map(a=>filter(a,[2,3])),linear:m.assertions.map(a=>filter(a,[1])),quadratic:m.assertions.map(a=>filter(a,[2])),cubic:m.assertions.map(a=>filter(a,[3]))};
    const cert=Object.fromEntries(Object.entries(groups).map(([k,a])=>[k,certificate(a,m.width)]));
    // Independent source-form evaluator (unexpanded arithmetic).
    const direct=x=>{
      if(m.name==="Select"){let [b,a,c,o,q]=x;return [mod(o-b*c-(1n-b)*a),mod(q-b*a-(1n-b)*c)]}
      if(!m.assertions.length)return [];
      let d=m.name==="BaseAlu"?1:5,res=[];
      const em=(a,b)=>{if(d===1)return [mod(a[0]*b[0])];let t=Array(9).fill(0n);for(let i=0;i<5;i++)for(let j=0;j<5;j++)t[i+j]+=a[i]*b[j];for(let k=8;k>=5;k--){t[k-5]+=t[k];t[k-3]-=t[k]}return t.slice(0,5).map(mod)};
      for(let s=0;s<4;s++){let o=x.slice(s*3*d,s*3*d+d),a=x.slice(s*3*d+d,s*3*d+2*d),b=x.slice(s*3*d+2*d,s*3*d+3*d);
        let [ga,gs,gm,gd,da,ds]=x.slice(m.main+10*s+3,m.main+10*s+9);
        let r=mod(ga+gs+gm+gd),g=mod(da+ds),ab=em(a,b),bo=em(b,o);
        res.push(mod(r*(r-1n)));for(let j=0;j<d;j++)res.push(mod(ga*(a[j]+b[j]-o[j])));for(let j=0;j<d;j++)res.push(mod(gs*(a[j]-b[j]-o[j])));for(let j=0;j<d;j++)res.push(mod(gm*(o[j]-ab[j])));for(let j=0;j<d;j++)res.push(mod(g*(d===1?bo[j]-a[j]:a[j]-bo[j])));
      }return res;
    };
    let tested=0;for(let i=0;i<64;i++){let x=Array.from({length:m.width},()=>i===0?0n:i===1?p-1n:rnd());let a=m.assertions.map(q=>evalp(q,x)),b=direct(x);ck(a.length===b.length&&a.every((v,j)=>v===b[j]),"source expression mismatch");tested++}
    reports.push({chip:m.name,width:m.width,main:m.main,preprocessed:m.prep,assertions:m.assertions.length,lookupMessages:m.lookups,degree:Math.max(0,...m.assertions.map(degree)),certificates:cert,sourceFormulaCases:tested,terms:m.assertions.reduce((n,a)=>n+a.size,0)});
  }
  // Synthetic generic cubic and affine checks; complete rank must not
  // depend on the batching challenge or on valid-row restrictions.
  for(let k=0;k<24;k++){let n=8,forms=Array.from({length:3},()=>sum(Array.from({length:n},(_,i)=>scale(v(i),rnd()))));
    let polys=[add(mul(forms[0],mul(forms[1],forms[2])),forms[1]),add(mul(forms[2],forms[2]),term("",7n))];
    let c=certificate(polys,n);ck(c.rank<=3,"generic feature rank");}
  return {schema:"air-feature-rank-v1",p:Number(p),source:"ProjectZKM/Ziren@6dfbec033e36ebf8231a785fb509fd0f5451f609",scope:"Complete explicit algebraic assertions for five source-audited recursion chips in ShardConstraintFolder; manually transcribed formulas, automatic coefficient-derivative rank and symbolic reconstruction; not automatic Rust extraction, not lookup elimination, no proof timing.",reports,genericChecks:24};
}
console.log(JSON.stringify(study(),null,2));
