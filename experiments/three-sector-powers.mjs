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
    const C=algorithm(A,B,R,K,N,c,{outer,middle});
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



function groupedHybrid(k,x,y,useCache){
  const cache=new Map(),extra={leftProducts:0,rightProducts:0,mixedProducts:0,cacheHits:0};
  const algorithm=(a,b,r,kdim,n,c,ctx)=>{
    if(r<4||kdim<2)return rectangular(a,b,r,kdim,n,c);
    const {outer,middle}=ctx;
    const row=Array(r),col=Array(n);
    for(let i=0;i<r;i++){
      let offset=0;outer.forEach((t,l)=>offset+=bit(i,l)*2**t);
      let v=0n;
      for(let s=0;s<kdim;s+=2){
        let xi=offset;middle.forEach((t,l)=>xi+=bit(s,l)*2**t);
        const key=middle[0]*2**k+xi;
        let q;
        if(useCache&&cache.has(key)){q=cache.get(key);extra.cacheHits++;}
        else {q=product(a[i*kdim+s],a[i*kdim+s+1],c);extra.leftProducts++;if(useCache)cache.set(key,q);}
        v=s===0?q:plus(v,q,c);
      }
      row[i]=v;
    }
    for(let j=0;j<n;j++){
      let v=0n;
      for(let s=0;s<kdim;s+=2){const q=product(b[s*n+j],b[(s+1)*n+j],c);extra.rightProducts++;v=s===0?q:plus(v,q,c);}
      col[j]=v;
    }
    const z=Array(r*n);
    for(let i=0;i<r;i++)for(let j=0;j<n;j++){
      let v=0n;
      for(let s=0;s<kdim;s+=2){
        const q=product(plus(a[i*kdim+s],b[(s+1)*n+j],c),plus(a[i*kdim+s+1],b[s*n+j],c),c);
        extra.mixedProducts++;v=s===0?q:plus(v,q,c);
      }
      z[i*n+j]=plus(plus(v,row[i],c,true),col[j],c,true);
    }
    return z;
  };
  return {...grouped(k,x,y,algorithm),...extra};
}

function choose(n,m){
  let r=1n;for(let j=1;j<=m;j++)r=r*BigInt(n-j+1)/BigInt(j);return r;
}

function cutBound(a,h,k){
  const d=BigInt(a+h-1),H=BigInt(h);let L=0n,Z=0n,Y=0n;
  for(let m=0;m<=k;m++){
    const count=choose(k,m)*2n**BigInt(k-m),y=H**BigInt(k-m)*d**BigInt(m),z=d**BigInt(k-m)*H**BigInt(m);
    L+=count*(y>z?y:z);Y+=count*y;Z+=count*z;
  }
  const source=(2n*d+H)**BigInt(k);
  if(Z!==source||Y!==(2n*H+d)**BigInt(k)||L<source||((a>1)!==(L>source)))throw Error("cut identity failed");
  return {lower:L,source};
}

function runHybrid(){
  let state=99n;const random=()=>{state=(1664525n*state+1013904223n)%4294967296n;return state%P;};
  let basis=0,cases=0,bounds=0;
  for(let a=1;a<=12;a++)for(let h=1;h<=12;h++)for(let k=1;k<=32;k++){cutBound(a,h,k);bounds++;}
  for(let k=1;k<=3;k++)for(let i=0;i<2**k;i++)for(let j=0;j<4**k;j++){
    const x=Array(2**k).fill(0n),y=Array(4**k).fill(0n);x[i]=1n;y[j]=1n;
    const t=ref(k,x,y);equal(groupedHybrid(k,x,y,false).z,t);equal(groupedHybrid(k,x,y,true).z,t);basis++;
  }
  const rows=[];
  for(let k=1;k<=6;k++){
    let counts;
    for(let i=0;i<4;i++){
      const x=Array.from({length:2**k},random),y=Array.from({length:4**k},random),t=ref(k,x,y);
      const b=grouped(k,x,y,classical),s=grouped(k,x,y,rectangular),u=groupedHybrid(k,x,y,false),v=groupedHybrid(k,x,y,true);
      equal(u.z,t);equal(v.z,t);equal(b.z,t);equal(s.z,t);
      if(u.mul-v.mul!==v.cacheHits||u.add!==v.add||v.leftProducts+v.cacheHits!==u.leftProducts)throw Error("cache accounting mismatch");
      const bound=cutBound(2,1,k);
      counts={k,sourceBudget:Number(bound.source),bilinearRankLowerBound:Number(bound.lower),classicalMul:b.mul,classicalAdd:b.add,strassenMul:s.mul,strassenAdd:s.add,uncachedMul:u.mul,cachedMul:v.mul,cachedAdd:v.add,sharedLeftProductsSaved:v.cacheHits,cachedLeftProducts:v.leftProducts,cachedRightProducts:v.rightProducts,mixedProducts:v.mixedProducts};cases++;
    }
    rows.push(counts);
  }
  return {field:String(P),basisPairs:basis,randomCases:cases,cutParameterChecks:bounds,rows};
}

if (process.argv.includes('--hybrid')) console.log(JSON.stringify(runHybrid(),null,2));
else console.log(JSON.stringify(run(),null,2));
