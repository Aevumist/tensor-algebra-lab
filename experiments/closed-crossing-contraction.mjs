// Complete exact synthetic scalar contractions, not native timings.
function contractedCrossing(){
 const p=2013265921n,mod=x=>(x%p+p)%p;
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const counts=()=>({mul:0,add:0,scale:0,mm:0});
 const add=(a,b,c)=>{c.add++;return mod(a+b)},sub=(a,b,c)=>{c.add++;return mod(a-b)},mul=(a,b,c)=>{c.mul++;return mod(a*b)};
 const vecadd=(a,b,c,minus=false)=>a.map((x,i)=>minus?sub(x,b[i],c):add(x,b[i],c));
 const square=(a,b,m,c,leaf)=>{
  if(m<=leaf||m%2!==0){
   let r=Array(m*m);
   for(let i=0;i<m;i++)for(let j=0;j<m;j++){let s=mul(a[i*m],b[j],c);for(let k=1;k<m;k++)s=add(s,mul(a[i*m+k],b[k*m+j],c),c);r[i*m+j]=s}return r
  }
  const h=m/2,block=(a,i,j)=>Array.from({length:h*h},(_,k)=>a[(i*h+Math.floor(k/h))*m+j*h+k%h]);
  const [a0,a1,a2,a3]=[block(a,0,0),block(a,0,1),block(a,1,0),block(a,1,1)], [b0,b1,b2,b3]=[block(b,0,0),block(b,0,1),block(b,1,0),block(b,1,1)];
  const S=(a,b)=>vecadd(a,b,c),D=(a,b)=>vecadd(a,b,c,true),M=(a,b)=>square(a,b,h,c,leaf);
  let t1=M(S(a0,a3),S(b0,b3)),t2=M(S(a2,a3),b0),t3=M(a0,D(b1,b3)),t4=M(a3,D(b2,b0)),t5=M(S(a0,a1),b3),t6=M(D(a2,a0),S(b0,b1)),t7=M(D(a1,a3),S(b2,b3));
  let z=[S(D(S(t1,t4),t5),t7),S(t3,t5),S(t2,t4),S(S(D(t1,t2),t3),t6)];
  return Array.from({length:m*m},(_,k)=>z[2*Number(Math.floor(k/m)>=h)+Number(k%m>=h)][(Math.floor(k/m)%h)*h+k%m%h])
 };
 const mm=(a,b,m,c,leaf)=>{c.mm++;return square(a,b,m,c,leaf)};
 function tr(a,b,m,c){let s=mul(a[0],b[0],c);for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(i||j)s=add(s,mul(a[i*m+j],b[j*m+i],c),c);return s}
 function sumTerms(vals,c){assert(vals.length>0,"sum");let s=vals[0];for(let i=1;i<vals.length;i++)s=add(s,vals[i],c);return s}
 function adjacent(f,n,m,leaf,shift=false){
  const [a,b,d,e]=shift?[f[1],f[2],f[3],f[0]]:f,c=counts();
  const vals=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)vals.push(tr(mm(a[i],b[j],m,c,leaf),mm(d[i],e[j],m,c,leaf),m,c));
  return {value:sumTerms(vals,c),c}
 }
 function rectangular(a,b,r,h,t,c,leaf,tile){
  assert(r%tile===0&&h%tile===0&&t%tile===0,"tile");
  let z=Array(r*t),get=(a,ld,i,j)=>Array.from({length:tile*tile},(_,k)=>a[(i+Math.floor(k/tile))*ld+j+k%tile]);
  for(let i=0;i<r;i+=tile)for(let j=0;j<t;j+=tile){
   let acc=null;for(let k=0;k<h;k+=tile){let v=mm(get(a,h,i,k),get(b,t,k,j),tile,c,leaf);acc=acc===null?v:vecadd(acc,v,c)}
   for(let k=0;k<tile*tile;k++)z[(i+Math.floor(k/tile))*t+j+k%tile]=acc[k]
  }return z
 }
 function opposite(f,n,m,leaf,tile){
  const [a,b,d,e]=f,c=counts(),q=m*m;
  const flattenL=x=>Array.from({length:q*n},(_,k)=>x[k%n][Math.floor(k/n)]);
  const flattenR=x=>x.flat();
  const u=rectangular(flattenL(a),flattenR(d),q,n,q,c,leaf,tile),v=rectangular(flattenL(b),flattenR(e),q,n,q,c,leaf,tile);
  let vals=[];for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++)for(let l=0;l<m;l++)vals.push(mul(u[(i*m+j)*q+k*m+l],v[(j*m+k)*q+l*m+i],c));
  return {value:sumTerms(vals,c),c}
 }
 function crossing(f,n,m,leaf){
  const [a,b,d,e]=f,c=counts(),u=a.map((x,i)=>mm(x,b[i],m,c,leaf)),v=d.map((x,i)=>mm(x,e[i],m,c,leaf)),terms=[];
  for(let i=0;i<n;i++){const x=tr(u[i],v[i],m,c);terms.push(add(x,x,c))}
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const mixed=(x,y,diag)=>vecadd(vecadd(mm(vecadd(x[i],x[j],c),vecadd(y[i],y[j],c),m,c,leaf),diag[i],c,true),diag[j],c,true);
   terms.push(tr(mixed(a,b,u),mixed(d,e,v),m,c));
  }
  let x=null,y=null;for(let i=0;i<n;i++){
   let s=mm(e[i],a[i],m,c,leaf),t=mm(b[i],d[i],m,c,leaf);
   x=x===null?s:vecadd(x,s,c);y=y===null?t:vecadd(y,t,c)
  }
  return {value:sub(sumTerms(terms,c),tr(x,y,m,c),c),c}
 }
 function direct(f,n,m){
  const [a,b,d,e]=f;let z=0n;
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++)for(let l=0;l<m;l++)
   z=mod(z+a[u][i*m+j]*b[v][j*m+k]*d[u][k*m+l]*e[v][l*m+i]);
  return z
 }
 let state=7n;const rand=()=>{state=(state*6364136223846793005n+1442695040888963407n)&((1n<<64n)-1n);return state%p};
 const fixture=(n,m)=>Array.from({length:4},()=>Array.from({length:n},()=>Array.from({length:m*m},rand)));
 const logical=c=>c.mul+c.add+c.scale;
 const ledger=r=>({...r.c,logical:logical(r.c)});
 let basis=0,dense=0,large=0;
 for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let d=0;d<8;d++)for(let e=0;e<8;e++){
  const f=[a,b,d,e].map(k=>Array.from({length:2},(_,i)=>Array.from({length:4},(_,j)=>i*4+j===k?1n:0n)));
  assert(crossing(f,2,2,2).value===direct(f,2,2),"basis");basis++
 }
 const rows=[];
 for(const [n,m] of [[2,2],[3,2],[4,4],[6,8],[8,8],[12,8],[16,8],[8,16],[16,16]]){
  let f=fixture(n,m),want=adjacent(f,n,m,m).value;
  if(n<=4&&m<=4){assert(want===direct(f,n,m),"direct");dense++}
  const methods=[];
  for(const leaf of [m,...[2,4,8].filter(k=>k<m)]){
   const a=adjacent(f,n,m,leaf),b=adjacent(f,n,m,leaf,true),r=crossing(f,n,m,leaf);
   assert(a.value===want&&b.value===want&&r.value===want,`adjacent/crossing ${n}/${m}/${leaf}`);
   methods.push({route:"adjacent",leaf,...ledger(a)},{route:"crossing",leaf,...ledger(r)})
  }
  const q=m*m,tile=[1,2,4,8,16].filter(t=>n%t===0&&q%t===0).at(-1);
  if(q*q*n<=262144){
   for(const leaf of [tile,...[2,4,8].filter(k=>k<tile)]){
    const r=opposite(f,n,m,leaf,tile);assert(r.value===want,"opposite");methods.push({route:"opposite",tile,leaf,...ledger(r)})
   }
  }else{
   function squareBudget(n,leaf){if(n<=leaf||n%2)return {mul:n**3,add:n*n*(n-1)};let q=squareBudget(n/2,leaf);return {mul:7*q.mul,add:7*q.add+18*(n/2)**2}}
   for(const leaf of [tile,...[2,4,8].filter(k=>k<tile)]){
    const z=squareBudget(tile,leaf),calls=2*(q/tile)**2*(n/tile),mul=calls*z.mul+q*q,add=calls*z.add+2*q*q*(n/tile-1)+q*q-1;
    methods.push({route:"opposite",tile,leaf,mul,add,scale:0,mm:calls,logical:mul+add,analytic:true})
   }
  }
  const best=methods.filter(x=>x.route!=="crossing").sort((a,b)=>a.logical-b.logical)[0],candidate=methods.filter(x=>x.route==="crossing").sort((a,b)=>a.logical-b.logical)[0];
  rows.push({n,m,best_direct:best,best_crossing:candidate,methods,saved_ops:best.logical-candidate.logical});
  large++;
 }
 for(const [n,m] of [[2,3],[3,2],[4,4],[8,4]])for(let t=0;t<4;t++){
  let f=fixture(n,m);if(t<3)f=f.map((x,j)=>x.map((a,i)=>a.map((v,k)=>t===0?0n:t===1?1n:(i+j+k)%2?p-1n:0n)));
  const want=direct(f,n,m);assert(crossing(f,n,m,2).value===want&&adjacent(f,n,m,m,true).value===want,"boundary");dense++
 }
 return {schema:"closed-crossing-contraction-v1",field:Number(p),basis_cases:basis,dense_boundary_cases:dense,complete_shapes:large,rows};
}
console.log(JSON.stringify(contractedCrossing(), null, 2));
