// Exact arithmetic reference; run: node experiments/three-sector-powers.mjs
// Not a timing benchmark. The digit convention is explained in docs/three-sector.md.
const P=2013265921n;
function add(a,b){return (a+b)%P;}

function sub(a,b){return (a+P-b)%P;}

function product(a,b,c){c.mul++;return a*b%P;}

function plus(a,b,c,negative=false){c.add++;return negative?sub(a,b):add(a,b);}

function combine(a,b,c,negative=false){return a.map((v,i)=>plus(v,b[i],c,negative));}

function classical(a,b,r,k,n,c){
  const z=Array(r*n).fill(0n);
  for(let i=0;i<r;i++)for(let j=0;j<n;j++){
    let v=product(a[i*k],b[j],c);
    for(let t=1;t<k;t++)v=plus(v,product(a[i*k+t],b[t*n+j],c),c);
    z[i*n+j]=v;
  }
  return z;
}

function block(a,stride,i,j,h){const out=[];for(let t=0;t<h;t++)out.push(...a.slice((i+t)*stride+j,(i+t)*stride+j+h));return out;}

function strassen(a,b,n,c){
  if(n===1)return [product(a[0],b[0],c)];
  const h=n/2;
  const [A,B,C,D]=[block(a,n,0,0,h),block(a,n,0,h,h),block(a,n,h,0,h),block(a,n,h,h,h)];
  const [E,F,G,H]=[block(b,n,0,0,h),block(b,n,0,h,h),block(b,n,h,0,h),block(b,n,h,h,h)];
  const s=(x,y)=>combine(x,y,c),d=(x,y)=>combine(x,y,c,true),m=(x,y)=>strassen(x,y,h,c);
  const p=m(s(A,D),s(E,H)),q=m(s(C,D),E),r=m(A,d(F,H)),t=m(D,d(G,E)),u=m(s(A,B),H),v=m(d(C,A),s(E,F)),w=m(d(B,D),s(G,H));
  const z00=s(d(s(p,t),u),w),z01=s(r,u),z10=s(q,t),z11=s(s(d(p,q),r),v);
  const z=[];
  for(let i=0;i<h;i++)z.push(...z00.slice(i*h,(i+1)*h),...z01.slice(i*h,(i+1)*h));
  for(let i=0;i<h;i++)z.push(...z10.slice(i*h,(i+1)*h),...z11.slice(i*h,(i+1)*h));
  return z;
}

function rectangular(a,b,r,k,n,c){
  const h=Math.min(r,k,n),z=Array(r*n).fill(0n);
  for(let i=0;i<r;i+=h)for(let j=0;j<n;j+=h)for(let t=0;t<k;t+=h){
    const q=strassen(block(a,k,i,t,h),block(b,n,t,j,h),h,c);
    for(let u=0;u<h;u++)for(let v=0;v<h;v++){
      const ix=(i+u)*n+j+v;z[ix]=t===0?q[u*h+v]:plus(z[ix],q[u*h+v],c);
    }
  }
  return z;
}

function bit(x,i){return (x>>i)&1;}

function ref(k,x,y){
  const z=Array(5**k).fill(0n);
  for(let j=0;j<4**k;j++)for(let i=0;i<2**k;i++){
    let oi=0,ok=true;
    for(let t=0;t<k;t++){
      const xd=bit(i,t),yd=(j>>(2*t))&3;
      if(yd===1||yd===2){if(xd!==yd-1){ok=false;break;}oi+=2*5**t;}
      else oi+=(yd+xd)*5**t;
    }
    if(ok)z[oi]=add(z[oi],x[i]*y[j]%P);
  }
  return z;
}

function grouped(k,x,y,algorithm){
  if(!Number.isInteger(k)||k<1||k>8||x.length!==2**k||y.length!==4**k)throw Error("unsupported dimensions");
  const z=Array(5**k).fill(0n),c={mul:0,add:0};
  for(let mask=0;mask<2**k;mask++){
    const outer=[],middle=[];
    for(let t=0;t<k;t++)(bit(mask,t)?middle:outer).push(t);
    const R=2**outer.length,K=2**middle.length,N=R;
    const A=Array(R*K),B=Array(K*N);
    for(let r=0;r<R;r++)for(let s=0;s<K;s++){
      let xi=0;outer.forEach((t,i)=>xi+=bit(r,i)*2**t);middle.forEach((t,i)=>xi+=bit(s,i)*2**t);A[r*K+s]=x[xi];
    }
    for(let s=0;s<K;s++)for(let j=0;j<N;j++){
      let yi=0;outer.forEach((t,i)=>yi+=3*bit(j,i)*4**t);middle.forEach((t,i)=>yi+=(1+bit(s,i))*4**t);B[s*N+j]=y[yi];
    }
    const C=algorithm(A,B,R,K,N,c);
    for(let r=0;r<R;r++)for(let j=0;j<N;j++){
      let zi=0;outer.forEach((t,i)=>zi+=(3*bit(j,i)+bit(r,i))*5**t);middle.forEach(t=>zi+=2*5**t);z[zi]=C[r*N+j];
    }
  }
  return {z,...c};
}

function equal(a,b){if(a.length!==b.length||a.some((v,i)=>v!==b[i]))throw Error("coefficient mismatch");}

function run(){
  let state=1n;
  const random=()=>{state=(1664525n*state+1013904223n)%4294967296n;return state%P;};
  let basis=0,randomCases=0;
  for(let k=1;k<=3;k++)for(let i=0;i<2**k;i++)for(let j=0;j<4**k;j++){
    const x=Array(2**k).fill(0n),y=Array(4**k).fill(0n);x[i]=1n;y[j]=1n;
    const target=ref(k,x,y);equal(grouped(k,x,y,classical).z,target);equal(grouped(k,x,y,rectangular).z,target);basis++;
  }
  const rows=[];
  for(let k=1;k<=6;k++){
    let counts;
    for(let trial=0;trial<4;trial++){
      const x=Array.from({length:2**k},random),y=Array.from({length:4**k},random),target=ref(k,x,y);
      const b=grouped(k,x,y,classical),s=grouped(k,x,y,rectangular);
      equal(b.z,target);equal(s.z,target);if(b.mul!==6**k)throw Error("incorrect classical count");
      counts={k,sourceBudget:5**k,independentMul:b.mul,independentAdd:b.add,groupedMul:s.mul,groupedAdd:s.add};randomCases++;
    }
    rows.push(counts);
  }
  return {field:String(P),basisPairs:basis,randomCases,rows};
}

console.log(JSON.stringify(run(),null,2));
