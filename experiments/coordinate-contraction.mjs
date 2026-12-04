const P=2013265921n;
function streaming(k,x,y){
  const out=Array(5**k).fill(0n),off=[[0,0]];
  function walk(t,x0,y0,z0,len){
    if(t===0){
      const q=[0n,0n,0n,0n,0n];
      for(let i=0;i<len;i++){
        const [dx,dy]=off[i],a=x0+dx,b=y0+dy;
        q[0]+=x[a]*y[b];q[1]+=x[a+1]*y[b];
        q[2]+=x[a]*y[b+1]+x[a+1]*y[b+2];
        q[3]+=x[a]*y[b+3];q[4]+=x[a+1]*y[b+3];
      }
      for(let i=0;i<5;i++)out[z0+i]=q[i]%P;
      return;
    }
    const a=2**t,b=4**t,c=5**t;
    walk(t-1,x0,y0,z0,len);walk(t-1,x0+a,y0,z0+c,len);
    for(let i=0;i<len;i++)off[i+len]=[off[i][0]+a,off[i][1]+b];
    walk(t-1,x0,y0+b,z0+2*c,2*len);
    walk(t-1,x0,y0+3*b,z0+3*c,len);walk(t-1,x0+a,y0+3*b,z0+4*c,len);
  }
  walk(k-1,0,0,0,1);return out;
}

function reference(k,x,y){
  const out=Array(5**k).fill(0n);
  for(let j=0;j<y.length;j++)for(let i=0;i<x.length;i++){
    if(x[i]===0n||y[j]===0n)continue;
    let idx=0,ok=true;
    for(let t=0;t<k;t++){
      const a=(i>>t)&1,b=(j>>(2*t))&3;
      if(b===1||b===2){if(a!==b-1){ok=false;break;}idx+=2*5**t;}
      else idx+=(a+b)*5**t;
    }
    if(ok)out[idx]=(out[idx]+x[i]*y[j])%P;
  }return out;
}

function factored(k,x,y){
  const out=Array(5**k).fill(0n);
  for(let mask=0;mask<2**k;mask++){
    const o=[[0,0,0]],s=[[0,0]];let y0=0,z0=0;
    for(let t=0;t<k;t++){
      const a=2**t,b=4**t,c=5**t;
      if((mask>>t)&1){y0+=b;z0+=2*c;const n=s.length;for(let i=0;i<n;i++)s.push([s[i][0]+a,s[i][1]+b]);}
      else{const n=o.length;for(let i=0;i<n;i++)o.push([o[i][0]+a,o[i][1]+3*b,o[i][2]+c]);}
    }
    for(const [a,,c] of o)for(const [,b,d] of o){
      let v=0n;for(const [dx,dy] of s)v+=x[a+dx]*y[y0+b+dy];
      out[z0+c+3*d]=v%P;
    }
  }return out;
}

function run(){
 let basis=0,dense=0,state=1n;
 const rand=()=>{state=(1664525n*state+1013904223n)%4294967296n;return state%P;};
 function check(k,x,y){const w=reference(k,x,y);for(const z of [streaming(k,x,y),factored(k,x,y)])if(w.some((v,i)=>v!==z[i]))throw Error("coefficient mismatch");}
 for(let k=1;k<=3;k++)for(let i=0;i<2**k;i++)for(let j=0;j<4**k;j++){const x=Array(2**k).fill(0n),y=Array(4**k).fill(0n);x[i]=1n;y[j]=1n;check(k,x,y);basis++;}
 for(let k=1;k<=6;k++){for(let t=0;t<4;t++){check(k,Array.from({length:2**k},rand),Array.from({length:4**k},rand));dense++;}check(k,Array(2**k).fill(P-1n),Array(4**k).fill(P-1n));dense++;}
 return {basisPairs:basis,densePairs:dense,field:String(P),rows:Array.from({length:8},(_,j)=>{const k=j+1;return {k,outputs:5**k,expandedIndexWords:2*4**k+5**k,factoredOffsetWords:5*3**k+2*2**k,streamScratchWords:2*(2**(k-1)),products:6**k,leafGroups:5**(k-1)};})};
}
console.log(JSON.stringify(run(),null,2));
