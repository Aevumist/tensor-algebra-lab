const P=2013265921n;
function mod(x){return x%P;}

function pow(x,n){let r=1n;while(n>0n){if(n&1n)r=r*x%P;x=x*x%P;n>>=1n;}return r;}

function choose(k,m){if(m<0||m>k)return 0;let c=1;for(let i=1;i<=m;i++)c=c*(k-i+1)/i;return c;}

function budget(a,k){
  const l=2*a+1,n=l**k;
  const rows=[];
  for(let m=0;m<=k;m++){
    const direct=choose(k,m)*(2*a)**(k-m)*a**m;
    const out=choose(k,m)*(2*a)**(k-m);
    rows.push({m,direct,outputs:out,packed:n,usePacking:n<direct});
  }
  return {a,k,output:n,direct:(3*a)**k,hybrid:rows.reduce((s,r)=>s+Math.min(r.direct,r.packed),0),selected:rows.filter(r=>r.usePacking).map(r=>r.m),rows};
}

function tables(a){
  const l=2*a+1,w=pow(31n,(P-1n)/BigInt(l)),iv=pow(BigInt(l),P-2n);
  if((P-1n)%BigInt(l)!==0n||pow(w,BigInt(l))!==1n)throw Error("root unavailable");
  for(let j=1;j<l;j++)if(pow(w,BigInt(j))===1n)throw Error("root not primitive");
  const f=[],v=[];
  for(let j=0;j<l;j++){
    f.push(Array.from({length:l},(_,i)=>pow(w,BigInt(i*j))));
    v.push(Array.from({length:l},(_,i)=>pow(w,BigInt((l-i*j%l)%l))*iv%P));
  }return {a,l,b:a+2,f,v};
}

function forward(data,k,radix,T,grade=null){
  if(k===0)return [data[0]];
  const n=radix**(k-1),h=T.l**(k-1),children=[];
  for(let i=0;i<radix;i++){
    const m=grade===null?null:grade-Number(i>0&&i<radix-1);
    if(m!==null&&(m<0||m>k-1))continue;
    children.push([i,forward(data.slice(i*n,(i+1)*n),k-1,radix,T,m)]);
  }
  const out=Array(T.l*h).fill(0n);
  for(let j=0;j<T.l;j++)for(let s=0;s<h;s++){
    let q=0n;for(const [i,c] of children)q+=T.f[j][i]*c[s];out[j*h+s]=q%P;
  }return out;
}

function inverseGrade(data,k,grade,T,out,base=0){
  if(k===0){out[base]=data[0];return;}
  const h=T.l**(k-1);
  for(let j=0;j<T.l;j++){
    const m=grade-Number(j===T.a);if(m<0||m>k-1)continue;
    const z=Array(h);
    for(let s=0;s<h;s++){let v=0n;for(let i=0;i<T.l;i++)v+=T.v[j][i]*data[i*h+s];z[s]=v%P;}
    inverseGrade(z,k-1,m,T,out,base+j*h);
  }
}

function gradePack(a,k,x,y,grades){
  const T=tables(a),X=forward(x,k,a,T),out=Array(T.l**k).fill(0n);
  for(const m of grades){
    const Y=forward(y,k,T.b,T,m);
    inverseGrade(Y.map((v,i)=>v*X[i]%P),k,m,T,out);
  }
  return out;
}

function direct(a,k,x,y){
  const l=2*a+1,b=a+2,out=Array(l**k).fill(0n);
  function visit(t,xi,yi,zi){
    if(t===k){out[zi]=(out[zi]+x[xi]*y[yi])%P;return;}
    const xp=a**t,yp=b**t,zp=l**t;
    for(let i=0;i<a;i++){
      visit(t+1,xi+i*xp,yi,zi+i*zp);
      visit(t+1,xi+i*xp,yi+(a-i)*yp,zi+a*zp);
      visit(t+1,xi+i*xp,yi+(a+1)*yp,zi+(a+1+i)*zp);
    }
  }
  visit(0,0,0,0);return out;
}

function countGrade(z,l,a,k){let m=0;for(let t=0;t<k;t++){if(z%l===a)m++;z=Math.floor(z/l);}return m;}

function run(){
  let state=123n;
  const rand=()=>{state=(1664525n*state+1013904223n)%4294967296n;return state%P;};
  let basis=0,dense=0,hybrid=0;
  function check(a,k,x,y,all){
    const w=direct(a,k,x,y),gs=all?Array.from({length:k+1},(_,i)=>i):budget(a,k).selected;
    const got=gradePack(a,k,x,y,gs);
    for(let i=0;i<w.length;i++){
      const selected=gs.includes(countGrade(i,2*a+1,a,k));
      if(got[i]!== (selected?w[i]:0n))throw Error("grade mismatch "+[a,k,i]);
    }
  }
  for(const a of [2,7])for(let i=0;i<a;i++)for(let j=0;j<a+2;j++){
    const x=Array(a).fill(0n),y=Array(a+2).fill(0n);x[i]=1n;y[j]=1n;
    check(a,1,x,y,true);basis++;
  }
  for(const [a,max] of [[2,4],[7,2]])for(let k=1;k<=max;k++){
    for(let t=0;t<3;t++){check(a,k,Array.from({length:a**k},rand),Array.from({length:(a+2)**k},rand),true);dense++;}
    check(a,k,Array(a**k).fill(P-1n),Array((a+2)**k).fill(P-1n),true);dense++;
  }
  for(const [a,k] of [[2,7],[2,8],[7,3],[7,4]]){
    check(a,k,Array.from({length:a**k},rand),Array.from({length:(a+2)**k},rand),false);hybrid++;
    if(budget(a,k).selected.length===0)throw Error("no packed grade");
  }
  const rows=[];
  for(const [a,max] of [[2,8],[7,5]])for(let k=1;k<=max;k++){const r=budget(a,k);rows.push({a,k,output:r.output,direct:r.direct,hybrid:r.hybrid,selected:r.selected});}
  return {field:String(P),basisPairs:basis,densePairs:dense,largeHybridPairs:hybrid,rows};
}
console.log(JSON.stringify(run(),null,2));
