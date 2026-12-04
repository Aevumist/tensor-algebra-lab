// Exact synthetic arithmetic. Null means structural zero, not a value-dependent optimization.
const P=2013265921n;
function pow(x,n){let r=1n;while(n>0n){if(n&1n)r=r*x%P;x=x*x%P;n>>=1n;}return r;}

function choose(n,m){let c=1;for(let i=1;i<=m;i++)c=c*(n-i+1)/i;return c;}

function ledger(){return {add:0,scale:0,neg:0,product:0};}

function total(c){return c.add+c.scale+c.neg+c.product;}

function sum(row,values,c){
 let v=null;
 for(let i=0;i<row.length;i++){
  const w=row[i],x=values[i];
  if(w===0n||x===null)continue;
  let t=x;
  if(w===P-1n){c.neg++;t=(P-x)%P;}
  else if(w!==1n){c.scale++;t=x*w%P;}
  if(v===null)v=t;else{c.add++;v=(v+t)%P;}
 }
 return v;
}

function tables(a,kind,shift){
 const L=2*a+1,b=a+2,n=kind==="projective"?L-2:L;
 if((P-1n)%BigInt(n))throw Error("root absent");
 const w=pow(31n,(P-1n)/BigInt(n)),iv=pow(BigInt(n),P-2n);
 const roots=Array.from({length:n},(_,i)=>pow(w,BigInt(i)));
 if(new Set(roots).size!==n)throw Error("root order");
 function f(d){
  const rows=roots.map(r=>Array.from({length:d},(_,j)=>pow(r,BigInt(j))));
  if(kind==="cyclic")return rows;
  return [Array.from({length:d},(_,j)=>j===0?1n:0n),...rows,Array.from({length:d},(_,j)=>j===d-1?1n:0n)];
 }
 const x=f(a),y=f(b);
 const inv=Array.from({length:L},(_,j)=>{
  const r=roots.map((_,i)=>pow(w,BigInt((n-i*j%n)%n))*iv%P);
  if(kind==="cyclic")return r;
  if(j===0||j===L-1)return Array.from({length:L},(_,i)=>i===j?1n:0n);
  return [j===n?P-1n:0n,...r,j===1?P-1n:0n];
 });
 if(shift)for(let i=0;i<L;i++){
  if(kind==="projective"&&(i===0||i===L-1))continue;
  x[i]=x[i].map(v=>v*iv%P);
  for(let j=0;j<L;j++)inv[j][i]=inv[j][i]*BigInt(n)%P;
 }
 // Test the actual bilinear evaluation/decoding tables, including moved normalization.
 for(let i=0;i<a;i++)for(let j=0;j<b;j++)for(let z=0;z<L;z++){
  let s=0n;for(let t=0;t<L;t++)s=(s+inv[z][t]*x[t][i]*y[t][j])%P;
  if(s!==BigInt(z===i+j))throw Error("table coefficient mismatch");
 }
 return {a,b,L,kind,x,y,inv};
}

function forwardX(x,k,T,c,offset=0){
 if(k===0)return [x[offset]];
 const n=T.a**(k-1),h=T.L**(k-1),kids=Array.from({length:T.a},(_,i)=>forwardX(x,k-1,T,c,offset+i*n));
 const out=Array(T.L*h);
 for(let s=0;s<h;s++){const vals=kids.map(q=>q[s]);for(let j=0;j<T.L;j++)out[j*h+s]=sum(T.x[j],vals,c);}
 return out;
}

function forwardY(y,k,T,grades,c,offset=0){
 if(k===0){if(grades.length!==1||grades[0]!==0)throw Error("leaf");return new Map([[0,[y[offset]]]]);}
 const n=T.b**(k-1),h=T.L**(k-1),kids=[];
 for(let i=0;i<T.b;i++){
  const g=Number(i>0&&i<T.b-1),wanted=grades.map(m=>m-g).filter(m=>m>=0&&m<k);
  kids.push(wanted.length?forwardY(y,k-1,T,wanted,c,offset+i*n):new Map());
 }
 const out=new Map();
 for(const m of grades){
  const children=kids.map((q,i)=>q.get(m-Number(i>0&&i<T.b-1))),z=Array(T.L*h);
  for(let s=0;s<h;s++){
   const vals=children.map(q=>q===undefined?null:q[s]);
   for(let j=0;j<T.L;j++)z[j*h+s]=sum(T.y[j],vals,c);
  }
  out.set(m,z);
 }
 return out;
}

function decode(z,k,m,T,c,out,base=0){
 if(k===0){out[base]=z[0]??0n;return;}
 const h=T.L**(k-1);
 for(let j=0;j<T.L;j++){
  const rem=m-Number(j===T.a);if(rem<0||rem>=k)continue;
  const q=Array(h);
  for(let s=0;s<h;s++)q[s]=sum(T.inv[j],Array.from({length:T.L},(_,i)=>z[i*h+s]),c);
  decode(q,k-1,rem,T,c,out,base+j*h);
 }
}

function direct(a,k,x,y,grades){
 const b=a+2,L=2*a+1,out=Array(L**k).fill(0n),want=new Set(grades);
 function visit(t,xi,yi,zi,m){
  if(t===k){if(want.has(m))out[zi]=(out[zi]+x[xi]*y[yi])%P;return;}
  const xp=a**t,yp=b**t,zp=L**t;
  for(let i=0;i<a;i++){
   visit(t+1,xi+i*xp,yi,zi+i*zp,m);
   visit(t+1,xi+i*xp,yi+(a-i)*yp,zi+a*zp,m+1);
   visit(t+1,xi+i*xp,yi+(a+1)*yp,zi+(a+1+i)*zp,m);
  }
 }
 visit(0,0,0,0,0);return out;
}

function points(a,k,m,kind){
 if(kind==="cyclic")return (2*a+1)**k;
 let v=0;for(let j=m;j<=k;j++)v+=choose(k,j)*(2*a-1)**j*2**(k-j);return v;
}

function budget(a,k,grades){
 let products=0,outputs=0;
 for(const m of grades){const q=choose(k,m)*(2*a)**(k-m);outputs+=q;products+=q*a**m;}
 return {products,outputs,operations:2*products-outputs};
}

function packed(a,k,x,y,grades,kind,joint,shift){
 const T=tables(a,kind,shift),cx=ledger(),cy=ledger(),ci=ledger(),cp=ledger(),X=forwardX(x,k,T,cx);
 const Y=joint?forwardY(y,k,T,grades,cy):null,out=Array(T.L**k).fill(0n);
 const byGrade=[];
 for(const m of grades){
  const v=joint?Y.get(m):forwardY(y,k,T,[m],cy).get(m);
  let products=0;
  const z=v.map((q,i)=>{if(q===null||X[i]===null)return null;products++;cp.product++;return q*X[i]%P;});
  if(products!==points(a,k,m,kind))throw Error("point support");
  decode(z,k,m,T,ci,out);
  byGrade.push({m,products});
 }
 return {out,counts:{kind,joint,shift,x:cx,y:cy,inverse:ci,point:cp,byGrade,operations:total(cx)+total(cy)+total(ci)+total(cp)}};
}

function assertEqual(x,y,label){const i=x.findIndex((v,j)=>v!==y[j]);if(x.length!==y.length||i>=0)throw Error(`${label}: coordinate ${i}: ${x[i]} != ${y[i]}`);}

function bigChoose(n,m){let c=1n;for(let i=1;i<=m;i++)c=c*BigInt(n-i+1)/BigInt(i);return c;}

function bigPoints(a,k,m,kind){
 if(kind==="cyclic")return BigInt(2*a+1)**BigInt(k);
 let r=0n;for(let j=m;j<=k;j++)r+=bigChoose(k,j)*BigInt(2*a-1)**BigInt(j)*2n**BigInt(k-j);
 return r;
}

function screen(a,k,kind){
 const rows=[];
 for(let m=1;m<=k;m++){
  const d=bigChoose(k,m)*BigInt(2*a)**BigInt(k-m)*BigInt(a)**BigInt(m),p=bigPoints(a,k,m,kind);
  rows.push({m,p,credit:2n*d-3n*p});
 }
 let best=null;
 for(const r of rows){
  const s=[r,...rows.filter(v=>v.m>r.m&&v.credit>0n)];
  const margin=s.reduce((z,v)=>z+v.credit,0n)-r.p;
  if(best===null||margin>best.margin)best={margin,grades:s.map(v=>v.m)};
 }
 return {a,k,kind,grades:best.grades,upperSaving:best.margin.toString(),notExcluded:best.margin>0n};
}

function verifyForms(a,k,kind){
 const T=tables(a,kind,false),N=T.L**k;
 function entry(mat,s,i,r){let v=1n;for(let j=0;j<k;j++){v=v*mat[s%T.L][i%r]%P;s=Math.floor(s/T.L);i=Math.floor(i/r);}return v;}
 function key(v){const first=v.find(x=>x!==0n);if(first===undefined)return null;const inv=pow(first,P-2n);return v.map(x=>(x*inv%P).toString()).join(",");}
 function count(i,radix,predicate){let g=0;for(let t=0;t<k;t++){g+=Number(predicate(i%radix));i=Math.floor(i/radix);}return g;}
 let checked=0;
 for(let m=1;m<=k;m++){
  const ys=Array.from({length:T.b**k},(_,i)=>i).filter(i=>count(i,T.b,j=>j>0&&j<T.b-1)===m);
  const zs=Array.from({length:N},(_,i)=>i).filter(i=>count(i,T.L,j=>j===a)===m);
  const X=new Set(),Y=new Set();
  for(let s=0;s<N;s++){
   const y=ys.map(i=>entry(T.y,s,i,T.b)),ky=key(y);if(ky===null)continue;
   const x=Array.from({length:a**k},(_,i)=>entry(T.x,s,i,a)),kx=key(x);
   if(x.filter(v=>v!==0n).length<2||y.filter(v=>v!==0n).length<2||X.has(kx)||Y.has(ky))throw Error("distinctness");
   let used=false;
   for(const z0 of zs){
    let z=z0,j=s,v=1n;for(let t=0;t<k;t++){v=v*T.inv[z%T.L][j%T.L]%P;z=Math.floor(z/T.L);j=Math.floor(j/T.L);}
    if(v!==0n){used=true;break;}
   }
   if(!used)throw Error("unused product");
   X.add(kx);Y.add(ky);checked++;
  }
  if(X.size!==points(a,k,m,kind))throw Error("form support");
 }
 return checked;
}

function run(){
 let state=123n;const rnd=()=>{state=(1664525n*state+1013904223n)%4294967296n;return state%P;};
 let basis=0,dense=0,formChecks=0;
 for(const a of [2,8])for(let i=0;i<a;i++)for(let j=0;j<a+2;j++){
  const x=Array(a).fill(0n),y=Array(a+2).fill(0n);x[i]=1n;y[j]=1n;
  const want=direct(a,1,x,y,[0,1]);
  for(const kind of a===2?["cyclic","projective"]:["projective"])for(const shift of [false,true])
   assertEqual(packed(a,1,x,y,[0,1],kind,true,shift).out,want,`basis ${a}/${i}/${j}/${kind}/${shift}`);
  basis++;
 }
 for(const [a,k] of [[2,2],[2,3],[2,4],[8,2],[8,3]])for(let trial=0;trial<3;trial++){
  const x=Array.from({length:a**k},()=>trial===2?P-1n:rnd()),y=Array.from({length:(a+2)**k},()=>trial===2?P-1n:rnd());
  const g=Array.from({length:k+1},(_,i)=>i),w=direct(a,k,x,y,g);
  for(const kind of a===2?["cyclic","projective"]:["projective"]){
   for(const [joint,shift] of [[false,false],[true,false],[true,true]])assertEqual(packed(a,k,x,y,g,kind,joint,shift).out,w,`dense ${a}/${k}/${trial}/${kind}/${joint}/${shift}`);
  }
  dense++;
 }
 for(const [a,k,kind] of [[2,1,"cyclic"],[2,2,"cyclic"],[2,3,"cyclic"],[2,1,"projective"],[2,2,"projective"],[2,3,"projective"],[8,1,"projective"],[8,2,"projective"]])formChecks+=verifyForms(a,k,kind);
 const profiles=[];
 for(const [a,k,g] of [[2,7,[2,3]],[2,8,[2,3]],[8,3,[1]],[8,4,[1,2]]]){
  const x=Array.from({length:a**k},rnd),y=Array.from({length:(a+2)**k},rnd),all=Array.from({length:k+1},(_,i)=>i),rest=all.filter(m=>!g.includes(m)),w=direct(a,k,x,y,g),comp=direct(a,k,x,y,rest),full=direct(a,k,x,y,all);
  const cases=[];
  for(const [kind,joint,shift] of a===2?[["cyclic",false,false],["cyclic",true,false],["projective",true,false],["projective",true,true]]:[["projective",false,false],["projective",true,false],["projective",true,true]]){
   const v=packed(a,k,x,y,g,kind,joint,shift);
   assertEqual(v.out,w,`selected ${a}/${k}/${kind}/${joint}/${shift}`);
   assertEqual(v.out.map((z,i)=>(z+comp[i])%P),full,"complete hybrid");
   cases.push(v.counts);
  }
  profiles.push({a,k,grades:g,direct:budget(a,k,g),directFull:budget(a,k,all),directComplement:budget(a,k,rest),cases});
 }
 const families=[[2,"cyclic"],[2,"projective"],[7,"cyclic"],[8,"projective"]];
 const screens=families.flatMap(([a,kind])=>Array.from({length:20},(_,i)=>screen(a,i+1,kind)));
 let subsetChecks=0;
 for(const [a,kind] of families)for(let k=1;k<=10;k++){
  const rows=Array.from({length:k},(_,i)=>{const m=i+1,p=bigPoints(a,k,m,kind),d=bigChoose(k,m)*BigInt(2*a)**BigInt(k-m)*BigInt(a)**BigInt(m);return {p,credit:2n*d-3n*p};});
  let best=null;
  for(let mask=1;mask<2**k;mask++){
   let u=0n,credit=0n;for(let i=0;i<k;i++)if((mask>>i)&1){if(rows[i].p>u)u=rows[i].p;credit+=rows[i].credit;}
   const z=credit-u;if(best===null||z>best)best=z;subsetChecks++;
  }
  if(best.toString()!==screen(a,k,kind).upperSaving)throw Error("subset optimizer");
 }
 return {field:String(P),basisPairs:basis,densePairs:dense,formChecks,hybridPairs:profiles.length,subsetChecks,profiles,screens};
}
console.log(JSON.stringify(run(),null,2));
