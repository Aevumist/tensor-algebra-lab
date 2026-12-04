// Exact synthetic reference and analytical array-access ledger. Not native timing.
function experiment(){
 const p=2013265921n,mod=x=>(x%p+p)%p,root=137n;
 const must=(x,m)=>{if(!x)throw Error(m)};
 function pow(a,e){let v=1n;while(e>0n){if(e&1n)v=mod(v*a);a=mod(a*a);e>>=1n}return v}
 const log=n=>Math.log2(n),rev=(i,k)=>{let r=0;for(let j=0;j<k;j++){r=2*r+(i&1);i>>=1}return r};
 function omega(n,inv=false){let a=pow(root,BigInt(2**27/n));return inv?pow(a,p-2n):a}
 must(pow(root,1n<<27n)===1n&&pow(root,1n<<26n)===p-1n,"root");
 const ledger=()=>({add:0,mul:0,data_reads:0,data_writes:0,plan_reads:0});
 function add(a,b,c){c.add++;return mod(a+b)}
 function sub(a,b,c){c.add++;return mod(a-b)}
 function mult(a,b,c){if(b===1n)return a;c.mul++;return mod(a*b)}
 function read(a,i,c){c.data_reads++;return a[i]}
 function write(a,i,v,c){c.data_writes++;a[i]=v}
 function weight(a,i,c){c.plan_reads++;return a[i]}
 function copy(a,c){return a.map((_,i)=>{c.data_reads++;c.data_writes++;return a[i]})}
 function bitreverse(a,c){for(let i=0;i<a.length;i++){let j=rev(i,log(a.length));if(i<j){let x=read(a,i,c),y=read(a,j,c);write(a,i,y,c);write(a,j,x,c)}}}
 function plan(n,e,g=3n){
  const N=n*2**e,k=log(n),q=2**e;
  must(Number.isInteger(k)&&n>=1&&N<=2**27&&g!==0n,"shape");
  let inv=pow(BigInt(n),p-2n),tw=[null],itw=[null];
  for(let h=1;h<N;h*=2){let w=omega(2*h),a=1n,b=[];for(let j=0;j<h;j++){b.push(a);a=mod(a*w)}tw[h]=b}
  for(let h=1;h<n;h*=2){let w=omega(2*h,true),a=1n,b=[];for(let j=0;j<h;j++){b.push(a);a=mod(a*w)}itw[h]=b}
  let diag=Array(n),combined=Array(n),a=1n,b=inv;
  for(let i=0;i<n;i++){let j=rev(i,k);diag[j]=a;combined[j]=b;if(i+1<n){a=mod(a*g);b=mod(b*g)}}
  return {n,N,k,q,tw,itw,inv,diag,combined,g,terminal:k===0?1:k%2?2:4};
 }
 function inverse2(a,P,h,c){
  for(let i=0;i<a.length;i+=2*h)for(let j=0;j<h;j++){
   let x=read(a,i+j,c),y=read(a,i+h+j,c),d=sub(x,y,c);
   write(a,i+j,add(x,y,c),c);write(a,i+h+j,mult(d,weight(P.itw[h],j,c),c),c);
  }
 }
 function inverse4(a,P,h,c){
  for(let i=0;i<a.length;i+=4*h)for(let j=0;j<h;j++){
   let x=read(a,i+j,c),y=read(a,i+h+j,c),z=read(a,i+2*h+j,c),t=read(a,i+3*h+j,c);
   let u=add(x,z,c),v=mult(sub(x,z,c),weight(P.itw[2*h],j,c),c),s=add(y,t,c),w=mult(sub(y,t,c),weight(P.itw[2*h],h+j,c),c);
   let small=weight(P.itw[h],j,c);
   write(a,i+j,add(u,s,c),c);write(a,i+h+j,mult(sub(u,s,c),small,c),c);
   write(a,i+2*h+j,add(v,w,c),c);write(a,i+3*h+j,mult(sub(v,w,c),small,c),c);
  }
 }
 function terminal(a,P,c){
  if(a.length===2)return [add(a[0],a[1],c),sub(a[0],a[1],c)];
  let u=add(a[0],a[2],c),v=sub(a[0],a[2],c),s=add(a[1],a[3],c),t=mult(sub(a[1],a[3],c),weight(P.itw[2],1,c),c);
  return [add(u,s,c),sub(u,s,c),add(v,t,c),sub(v,t,c)];
 }
 function fwd2(a,P,h,c){
  for(let i=0;i<a.length;i+=2*h)for(let j=0;j<h;j++){
   let x=read(a,i+j,c),y=mult(read(a,i+h+j,c),weight(P.tw[h],j,c),c);
   write(a,i+j,add(x,y,c),c);write(a,i+h+j,sub(x,y,c),c);
  }
 }
 function local4(x,y,z,t,P,h,j,c){
  let w=weight(P.tw[h],j,c),b=mult(y,w,c),d=mult(t,w,c);
  let u=add(x,b,c),v=sub(x,b,c),s=mult(add(z,d,c),weight(P.tw[2*h],j,c),c),r=mult(sub(z,d,c),weight(P.tw[2*h],h+j,c),c);
  return [add(u,s,c),add(v,r,c),sub(u,s,c),sub(v,r,c)];
 }
 function fwd4(a,P,h,c){
  for(let i=0;i<a.length;i+=4*h)for(let j=0;j<h;j++){
   const v=local4(read(a,i+j,c),read(a,i+h+j,c),read(a,i+2*h+j,c),read(a,i+3*h+j,c),P,h,j,c);
   for(let k=0;k<4;k++)write(a,i+k*h+j,v[k],c);
  }
 }
 function first(x,out,base,P,c){
  const q=P.q,r=x.length;
  for(let j=0;j<q;j++){
   if(r===1)write(out,base+j,x[0],c);
   else if(r===2){let b=mult(x[1],weight(P.tw[q],j,c),c);write(out,base+j,add(x[0],b,c),c);write(out,base+q+j,sub(x[0],b,c),c)}
   else {let v=local4(...x,P,q,j,c);for(let k=0;k<4;k++)write(out,base+k*q+j,v[k],c)}
  }
 }
 function prefix(a,P,c){for(let w=P.n;w>P.terminal;w/=4)inverse4(a,P,w/4,c)}
 function expand(a,P,c){
  const out=Array(P.N);
  for(let i=0;i<P.n;i++){let x=read(a,i,c);for(let j=0;j<P.q;j++)write(out,i*P.q+j,x,c)}
  return out
 }
 function forwardSuffix(a,P,c,h){for(;h<P.N;h*=4)fwd4(a,P,h,c)}
 function run(input,P,mode,coeffOnly=false){
  let c=ledger(),a=coeffOnly?input:copy(input,c),out=Array(P.N),r=P.terminal;
  if(mode==="radix2"&&!coeffOnly){
   for(let h=P.n/2;h>=1;h/=2)inverse2(a,P,h,c);
   for(let i=0;i<P.n;i++)write(a,i,mult(read(a,i,c),P.inv,c),c);
  }else if(!coeffOnly){
   prefix(a,P,c);
   if(P.n>1)for(let i=0;i<P.n;i+=r){
    let x=terminal(Array.from({length:r},(_,j)=>read(a,i+j,c)),P,c);
    for(let j=0;j<r;j++){
     let b=mode==="joint"?weight(P.combined,i+j,c):P.inv;
     x[j]=mult(x[j],b,c);write(a,i+j,x[j],c);
    }
    if(mode==="joint")first(x,out,i*P.q,P,c);
   }else if(mode==="joint")first([read(a,0,c)],out,0,P,c);
  }
  if(!coeffOnly&&mode!=="joint"){
   for(let i=0;i<P.n;i++){let b=weight(P.diag,i,c);if(b!==1n)write(a,i,mult(read(a,i,c),b,c),c)}
  }
  if(mode==="radix2"){out=expand(a,P,c);for(let h=P.q;h<P.N;h*=2)fwd2(out,P,h,c)}
  else if(mode==="radix4"){
   out=expand(a,P,c);
   if(r===2)fwd2(out,P,P.q,c);
   forwardSuffix(out,P,c,r===2?2*P.q:P.q)
  }else if(mode==="compact"){
   for(let i=0;i<P.n;i+=r){let x=Array.from({length:r},(_,j)=>read(a,i+j,c));first(x,out,i*P.q,P,c)}
   forwardSuffix(out,P,c,r*P.q)
  }else if(mode==="joint"){
   must(!coeffOnly,"joint requires witness input");forwardSuffix(out,P,c,r*P.q)
  }else throw Error("mode");
  if(!coeffOnly)bitreverse(a,c);
  return {coeff:coeffOnly?null:a,out,c}
 }
 function analytic(n,e,mode,coeffOnly=false){
  const P=plan(n,e),N=P.N,r=P.terminal,q=P.q,c=ledger();
  function butterfly2(size,h){c.add+=size;c.mul+=(size/(2*h))*(h-1);c.data_reads+=size;c.data_writes+=size;c.plan_reads+=size/2}
  function butterfly4(size,h){c.add+=2*size;c.mul+=(size/(4*h))*(4*h-3);c.data_reads+=size;c.data_writes+=size;c.plan_reads+=3*size/4}
  if(!coeffOnly){
   c.data_reads+=n;c.data_writes+=n;
   if(mode==="radix2"){for(let h=n/2;h>=1;h/=2)butterfly2(n,h);c.data_reads+=n;c.data_writes+=n;if(n!==1)c.mul+=n}
   else{
    for(let w=n;w>r;w/=4)butterfly4(n,w/4);
    if(n>1){
     c.data_reads+=n;c.data_writes+=n;c.add+=r===2?n:2*n;
     if(r===4){c.mul+=n/4;c.plan_reads+=n/4}
     if(mode==="joint"){c.plan_reads+=n;c.mul+=P.combined.filter(x=>x!==1n).length}
     else c.mul+=n;
    }else if(mode==="joint")c.data_reads++;
   }
   if(mode!=="joint"){let count=P.diag.filter(x=>x!==1n).length;c.plan_reads+=n;c.mul+=count;c.data_reads+=count;c.data_writes+=count}
  }
  if(mode==="radix2"||mode==="radix4"){
   c.data_reads+=n;c.data_writes+=N;
   if(mode==="radix2"){for(let h=q;h<N;h*=2)butterfly2(N,h)}
   else{let h=q;if(r===2){butterfly2(N,h);h*=2}for(;h<N;h*=4)butterfly4(N,h)}
  }else{
   if(mode==="compact")c.data_reads+=n;
   c.data_writes+=N;
   if(r===2){c.add+=N;c.mul+=(n/2)*(q-1);c.plan_reads+=N/2}
   else if(r===4){c.add+=2*N;c.mul+=(n/4)*(4*q-3);c.plan_reads+=3*N/4}
   for(let h=r*q;h<N;h*=4)butterfly4(N,h)
  }
  if(!coeffOnly){let fixed=2**Math.ceil(log(n)/2);c.data_reads+=n-fixed;c.data_writes+=n-fixed}
  return c
 }
 const eq=(a,b,m)=>must(a.length===b.length&&a.every((v,i)=>v===b[i]),m);
 function oracle(input,P,coeffOnly=false){
  let a;
  if(coeffOnly)a=Array.from({length:P.n},(_,i)=>input[rev(i,P.k)]);
  else{
   const w=omega(P.n,true);
   a=Array.from({length:P.n},(_,k)=>{let step=pow(w,BigInt(k)),v=1n,s=0n;for(let x of input){s=mod(s+x*v);v=mod(v*step)}return mod(s*P.inv*pow(P.g,BigInt(k)))})
  }
  const w=omega(P.N);let x=1n;const out=Array.from({length:P.N},()=>{let s=0n;for(let k=a.length-1;k>=0;k--)s=mod(s*x+a[k]);x=mod(x*w);return s});return {coeff:a,out}
 }
 let state=5n;function rand(){state=(state*6364136223846793005n+1442695040888963407n)&((1n<<64n)-1n);return state%p}
 let basis=0,dense=0,ledgerChecks=0;
 for(let n of [1,2,4,8,16,32,64])for(let e=0;e<=3;e++)for(let g of [1n,3n]){
  const P=plan(n,e,g);
  let cases=[Array.from({length:n},rand),Array(n).fill(p-1n),Array.from({length:n},(_,i)=>i%2?0n:p-1n)];
  if(n<=8)for(let i=0;i<n;i++)cases.push(Array.from({length:n},(_,j)=>i===j?1n:0n));
  for(let k=0;k<cases.length;k++){
   let x=cases[k];if(k<3)dense++;else basis++;
   for(let coeffOnly of [false,true]){
    let want=oracle(x,P,coeffOnly);
    for(let mode of coeffOnly?["radix2","radix4","compact"]:["radix2","radix4","compact","joint"]){
     let z=run(x,P,mode,coeffOnly);eq(z.out,want.out,`${n}/${e}/${g}/${mode}/out`);if(!coeffOnly)eq(z.coeff,want.coeff,"coeff");
     if(g===3n&&k===0){let a=analytic(n,e,mode,coeffOnly);must(JSON.stringify(a)===JSON.stringify(z.c),"ledger");ledgerChecks++}
    }
   }
  }
 }
 const profiles=[{n:65536,e:2,rows:4,joint:true},{n:65536,e:2,rows:20,joint:false},{n:4096,e:2,rows:4,joint:false}];
 const budget=profiles.map(x=>{
  let compare={};for(let mode of x.joint?["radix2","radix4","compact","joint"]:["radix2","radix4","compact"])compare[mode]=analytic(x.n,x.e,mode,!x.joint);
  let ref=compare.radix4,newer=compare[x.joint?"joint":"compact"];
  return {...x,per_row:compare,delta:{mul:(ref.mul-newer.mul)*x.rows,add:(ref.add-newer.add)*x.rows,data_read_words:(ref.data_reads-newer.data_reads)*x.rows,data_write_words:(ref.data_writes-newer.data_writes)*x.rows}}
 });
 const sum=key=>budget.reduce((v,r)=>v+r.delta[key],0);
 const base=budget.reduce((v,r)=>v+r.rows*(r.per_row.radix4.data_reads+r.per_row.radix4.data_writes),0);
 const baseMul=budget.reduce((v,r)=>v+r.rows*r.per_row.radix4.mul,0);
 return {schema:"joint-interpolation-lde-v1",field:Number(p),checks:{basis_input_vectors:basis,dense_boundary_input_vectors:dense,independent_ledger:ledgerChecks},profile_shapes:budget,aggregate:{baseline_data_words:base,candidate_data_words:base-sum("data_read_words")-sum("data_write_words"),saved_data_bytes:4*(sum("data_read_words")+sum("data_write_words")),baseline_nonunit_mul:baseMul,candidate_nonunit_mul:baseMul-sum("mul"),saved_nonunit_mul:sum("mul"),saved_add:sum("add")}};
}
console.log(JSON.stringify(experiment(), null, 2));
