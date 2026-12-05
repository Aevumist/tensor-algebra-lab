// Standalone exact synthetic crossing certificates. No cryptographic protocol or native timing.
function experiment(){
 const P=2013265921n;
 const must=(x,m)=>{if(!x)throw Error(m)};
 const mod=(a,p=P)=>(a%p+p)%p;
 function power(a,e,p=P){let v=1n;while(e){if(e&1n)v=mod(v*a,p);a=mod(a*a,p);e>>=1n}return v}
 const inverse=(a,p=P)=>{must(mod(a,p)!==0n,"zero inverse");return power(mod(a,p),p-2n,p)};
 function binom(n,k){if(k<0)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
 function det(a){if(!a.length)return 1n;let s=0n;for(let j=0;j<a.length;j++)if(a[0][j])s+=(j%2?-1n:1n)*a[0][j]*det(a.slice(1).map(r=>r.filter((_,k)=>k!==j)));return s}
 const energy=a=>a.reduce((s,i)=>s+2*i+1,0);
 const skey=a=>a.join(",");
 const memo=new Map(),ememo=new Map();
 function states(H){if(H<0)return [];if(memo.has(H))return memo.get(H);const r=[];function walk(i,b,a){r.push(a);for(let j=i;2*j+1<=b;j++)walk(j+1,b-2*j-1,[...a,j])}walk(0,H,[]);r.sort((a,b)=>energy(a)-energy(b)||skey(a).localeCompare(skey(b)));memo.set(H,r);return r}
 function at(e){if(e<0)return [];if(!ememo.has(e))ememo.set(e,states(e).filter(a=>energy(a)===e));return ememo.get(e)}
 function act(ops,beta){let state=[...beta],sign=1n;for(let j=ops.length-1;j>=0;j--){const [create,m]=ops[j];const n=state.filter(x=>x<m).length,has=state.includes(m);if(create===has)return null;if(n%2)sign=-sign;if(create)state.splice(n,0,m);else state.splice(n,1)}return {state,sign}}
 const coeffCache=new Map();
 function elem(I,a,b){
  const key=[I,a,b].map(skey).join("|");if(coeffCache.has(key))return coeffCache.get(key);
  const c0=a.filter(i=>!b.includes(i)),d0=b.filter(i=>!a.includes(i)),common=a.filter(i=>b.includes(i));
  const r=I.length-c0.length-d0.length;let ans=0n;
  if(r>=0&&r%2===0&&r/2<=common.length){
   function choose(j,s){if(s.length===r/2){const c=[...c0,...s].sort((x,y)=>x-y),d=[...d0,...s].sort((x,y)=>x-y);const ac=act([...c.map(x=>[true,x]),...d.map(x=>[false,x])],b);must(ac&&skey(ac.state)===skey(a),"normal monomial");ans+=ac.sign*det(I.map(i=>[...c.map(x=>binom(x,i)),...d.map(x=>binom(-x-1,i))]));return}for(let k=j;k<common.length;k++)choose(k+1,[...s,common[k]])}
   choose(0,[]);
  }
  coeffCache.set(key,ans);return ans
 }
 // Independent expansion of the normal product, no determinant or subset formula.
 function directElem(I,a,b){let ans=0n;const modes=[...new Set([...a,...b])];function rec(j,ops,w){if(j===I.length){let sign=1n;for(let i=0;i<ops.length;i++)for(let k=i+1;k<ops.length;k++)if(!ops[i][0]&&ops[k][0])sign=-sign;const norm=[...ops.filter(x=>x[0]),...ops.filter(x=>!x[0])];const ac=act(norm,b);if(ac&&skey(ac.state)===skey(a))ans+=w*sign*ac.sign;return}for(const m of modes)for(const c of [true,false]){const v=binom(c?m:-m-1,I[j]);if(v)rec(j+1,[...ops,[c,m]],w*v)}}rec(0,[],1n);return ans}
 let normalChecks=0;for(const I of states(8).slice(1))for(const a of states(8))for(const b of states(8)){must(elem(I,a,b)===directElem(I,a,b),"normal coefficient oracle");normalChecks++}
 function invMat(A,p){const n=A.length;let a=A.map((r,i)=>[...r.map(x=>mod(x,p)),...Array.from({length:n},(_,j)=>i===j?1n:0n)]);for(let i=0;i<n;i++){const j=a.findIndex((r,k)=>k>=i&&r[i]!==0n);must(j>=0,"C singular");[a[i],a[j]]=[a[j],a[i]];const v=inverse(a[i][i],p);a[i]=a[i].map(x=>mod(x*v,p));for(let k=0;k<n;k++)if(k!==i&&a[k][i]){const t=a[k][i];a[k]=a[k].map((x,l)=>mod(x-t*a[i][l],p))}}const B=a.map(r=>r.slice(n));for(let i=0;i<n;i++)for(let j=0;j<n;j++)must(mod(A[i].reduce((s,v,k)=>s+v*B[k][j],0n),p)===(i===j?1n:0n),"C inverse");return B}
 function factor(A,p){let n=A.length,R=A.map(r=>r.map(x=>mod(x,p))),terms=[];while(true){let i=R.findIndex(r=>r.some(x=>x));if(i<0)break;let j=R[i].findIndex(x=>x),v=inverse(R[i][j],p),u=R.map(r=>r[j]),w=R[i].map(x=>mod(x*v,p));terms.push([u,w]);for(let r=0;r<n;r++)if(u[r])for(let c=0;c<n;c++)if(w[c])R[r][c]=mod(R[r][c]-u[r]*w[c],p)}
  let reconstructed=Array.from({length:n},()=>Array(n).fill(0n)),nzU=0,nzV=0,outer=0;
  for(const [u,v] of terms){const iu=u.map((x,i)=>[x,i]).filter(x=>x[0]),iv=v.map((x,i)=>[x,i]).filter(x=>x[0]);nzU+=iu.length;nzV+=iv.length;outer+=iu.length*iv.length;for(const [x,i] of iu)for(const [y,j] of iv)reconstructed[i][j]=mod(reconstructed[i][j]+x*y,p)}
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)must(reconstructed[i][j]===mod(A[i][j],p),"factor reconstruction");
  return {rank:terms.length,nz_u:nzU,nz_v:nzV,outer_contributions:outer,reconstructed_entries:n*n}
 }
 const group=(a,key)=>{const m=new Map();for(const x of a){const k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return [...m.values()]};
 function paper(H,E,s,fields){
  const Is=states(H).slice(1),As=states(E),is=group(Is,a=>a.length),es=group(As,energy);
  const result={H2:H,E2:E,shift:s,dimension_x:Is.length,dimension_y:As.length,full_cut_rank:Is.length*As.length,integer_coefficient_checks:0,fields:[]};
  let aggregates=fields.map(p=>({field:Number(p),plus:{rank:0,nz_u:0,nz_v:0,outer_contributions:0,reconstructed_entries:0},minus:{rank:0,nz_u:0,nz_v:0,outer_contributions:0,reconstructed_entries:0},preconditioned_checks:0}));
  for(const I of is){const m=I[0].length,C=I.map(a=>I.map(b=>((m*(m-1)/2+a.reduce((x,y)=>x+y,0))%2?-1n:1n)*det(a.map(i=>b.map(j=>binom(i+j,i))))));const invs=fields.map(p=>invMat(C,p));
   for(const A of es){const w=A.length,n=I.length*w,plus=Array.from({length:n},()=>Array(n).fill(0n)),minus=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<I.length;i++)for(let j=0;j<I.length;j++){const h=energy(I[i]),hp=energy(I[j]),L=(h+hp)/2-1;must(Number.isInteger(L)&&L>=0,"multiplier exponent");for(let a=0;a<w;a++)for(let b=0;b<w;b++){let u=0n,v=0n;for(let l=0;l<=L;l++){const z=(l%2?-1n:1n)*binom(L,l);for(const g of at(energy(A[b])+hp+2*(s-l)))u+=z*elem(I[i],A[a],g)*elem(I[j],g,A[b]);for(const g of at(energy(A[b])-hp-2*s+2*l))v+=z*elem(I[j],A[a],g)*elem(I[i],g,A[b])}if(m%2===0)v=-v;plus[i*w+a][j*w+b]=u;minus[i*w+b][j*w+a]=v;must(u+v===(a===b?C[i][j]:0n),"integer crossing identity");result.integer_coefficient_checks++}}
    for(let f=0;f<fields.length;f++){const p=fields[f],Q=invs[f],agg=aggregates[f];function pre(B){return B.map((r,idx)=>{const i=Math.floor(idx/w),a=idx%w;return r.map((_,j)=>mod(Q[i].reduce((sum,q,k)=>sum+q*B[k*w+a][j],0n),p))})}const U=pre(plus),V=pre(minus);for(let i=0;i<I.length;i++)for(let j=0;j<I.length;j++)for(let a=0;a<w;a++)for(let b=0;b<w;b++){must(mod(U[i*w+a][j*w+b]+V[i*w+b][j*w+a],p)===(i===j&&a===b?1n:0n),"preconditioned identity");agg.preconditioned_checks++}for(const [name,B] of [["plus",U],["minus",V]]){const r=factor(B,p);for(const k of Object.keys(r))agg[name][k]+=r[k]}}
   }
  }
  result.fields=aggregates;return result
 }
 const paperCases=[4,6,8,10,12,14,16].map(H=>paper(H,H,0,H<=12?[P,2n]:[P]));
 paperCases.push(paper(8,12,-2,[P]),paper(12,8,2,[P]));
 // Elementary two-cut decomposition: aligned R is swap, crossed R is vv^T.
 function eigen(n,k,t,j,plus){let v=0n;if(plus){if(j>t)return 0n;for(let l=0;l<=t-j;l++)v+=(l%2?-1n:1n)*binom(k-j,l)*2n**BigInt(k-j-l)}else{for(let l=t+1;l<=j;l++)v+=(l%2?-1n:1n)*binom(j,l)*BigInt(n)**BigInt(l)*BigInt(n+1)**BigInt(j-l)}return mod(v)}
 function ranks(n,k,t){const a=BigInt(n*(n-1)/2),s=BigInt(n*(n+1)/2),d=BigInt(n*n);let rp=0n,rm=0n,up=0n,um=0n;for(let j=0;j<=k;j++){const x=binom(k,j)*a**BigInt(j)*s**BigInt(k-j),y=binom(k,j)*(d-1n)**BigInt(k-j);if(j<=t)up+=x;if(j>t)um+=y;if(eigen(n,k,t,j,true))rp+=x;if(eigen(n,k,t,j,false))rm+=y}return {rp,rm,up,um}}
 function basis(n,plus){
  const r=[],idx=(i,j)=>i*n+j,half=inverse(2n),invN=inverse(BigInt(n)),diag=Array.from({length:n},(_,i)=>idx(i,i));
  if(plus){for(let i=0;i<n;i++)r.push({cat:0,u:[[idx(i,i),1n]],v:[[idx(i,i),1n]]});for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(const sign of [1n,-1n])r.push({cat:sign===1n?0:1,u:[[idx(i,j),1n],[idx(j,i),mod(sign)]],v:[[idx(i,j),half],[idx(j,i),mod(sign*half)]]})}
  else{r.push({cat:1,u:diag.map(i=>[i,1n]),v:diag.map(i=>[i,invN])});for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)r.push({cat:0,u:[[idx(i,j),1n]],v:[[idx(i,j),1n]]});for(let i=0;i<n-1;i++)r.push({cat:0,u:[[diag[i],1n],[diag[n-1],P-1n]],v:diag.map((x,j)=>[x,mod((j===i?1n:0n)-invN)])})}
  must(r.length===n*n,"basis dimension");for(let i=0;i<r.length;i++)for(let j=0;j<r.length;j++){let d=0n;for(const [a,x] of r[i].v)for(const [b,y] of r[j].u)if(a===b)d+=x*y;must(mod(d)===(i===j?1n:0n),"dual basis")}
  for(const b of r){const u=Array(n*n).fill(0n);for(const [i,x] of b.u)u[i]=x;const expect=plus?(b.cat?P-1n:1n):(b.cat?BigInt(n):0n),tr=diag.reduce((s,i)=>s+u[i],0n);for(let i=0;i<n*n;i++){const a=Math.floor(i/n),c=i%n,got=plus?u[idx(c,a)]:(a===c?tr:0n);must(mod(got)===mod(expect*u[i]),"eigenbasis")}}
  return r
 }
 const addMap=(m,k,v)=>{v=mod((m.get(k)||0n)+v);if(v)m.set(k,v);else m.delete(k)};
 function tensorPairs(a,b,d){const out=[];for(const [i,x] of a)for(const [j,y] of b)out.push([i*d+j,mod(x*y)]);return out}
 function material(n,k,t,plus){const d=n*n,D=d**k,B=basis(n,plus),out=new Map(),ledger={rank:0,nz_u:0,nz_v:0,outer_contributions:0};
  function rec(l,j,u,v){if(l===k){const z=eigen(n,k,t,j,plus);if(!z)return;ledger.rank++;ledger.nz_u+=u.length;ledger.nz_v+=v.length;ledger.outer_contributions+=u.length*v.length;for(const [r,x] of u)for(const [c,y] of v)addMap(out,r*D+c,z*x*y);return}for(const b of B)rec(l+1,j+b.cat,tensorPairs(u,b.u,d),tensorPairs(v,b.v,d))}
  rec(0,0,[[0,1n]],[[0,1n]]);return {out,ledger}
 }
 function digits(x,d,k){const a=Array(k);for(let i=k-1;i>=0;i--){a[i]=x%d;x=Math.floor(x/d)}return a}
 const fromDigits=(a,d)=>a.reduce((s,v)=>s*d+v,0);
 function crossKey(key,n,k){const d=n*n,D=d**k,r=digits(Math.floor(key/D),d,k),c=digits(key%D,d,k);const x=r.map((a,i)=>Math.floor(a/n)*n+c[i]%n),y=c.map((a,i)=>Math.floor(a/n)*n+r[i]%n);return fromDigits(x,d)*D+fromDigits(y,d)}
 function checkMap(a,b,m){must(a.size===b.size,m+" size");for(const [k,v] of a)must(b.get(k)===v,m+" entry")}
 function elementary(n,k,t){
  const d=n*n,D=d**k,A=material(n,k,t,true),B=material(n,k,t,false),R=ranks(n,k,t);
  must(BigInt(A.ledger.rank)===R.rp&&BigInt(B.ledger.rank)===R.rm,"rank counts");
  const want=new Map(); // Independent expansion in swap monomials, no eigenbasis.
  for(let r=0;r<D;r++){const a=digits(r,d,k);for(let mask=0;mask<2**k;mask++){let j=0;const c=a.map((x,i)=>{if(!(mask>>i&1))return x;j++;return x%n*n+Math.floor(x/n)});let z=0n;for(let l=0;l<=Math.min(t,j);l++)z+=(l%2?-1n:1n)*binom(j,l);if(z)addMap(want,r*D+fromDigits(c,d),z)}}
  checkMap(A.out,want,"plus swap expansion");const sum=new Map(A.out);for(const [key,v] of B.out)addMap(sum,crossKey(key,n,k),v);must(sum.size===D,"complete target support");for(let i=0;i<D;i++)must(sum.get(i*D+i)===1n,"target identity");
  return {n,k,threshold:t,terminal_dimension:n**k,direct_cut_rank:D,plus:A.ledger,minus:B.ledger,plus_sparse_entries:A.out.size,minus_sparse_entries:B.out.size,verified_target_entries:D*D}
 }
 const cases=[[2,1,0],[2,2,0],[2,3,1],[3,1,0],[3,2,0],[3,3,0],[3,3,1],[4,2,0],[4,3,0]];
 const elementaryCases=cases.map(x=>elementary(...x));
 const screen=[];for(const n of [2,3,4,8])for(let k=1;k<=16;k++){let best=null;for(let t=0;t<k;t++){const r=ranks(n,k,t),m=r.rp>r.rm?r.rp:r.rm;if(best===null||m<best.m)best={t,...r,m}}const D=BigInt(n)**BigInt(2*k);screen.push({n,k,threshold:best.t,direct_cut_rank:String(D),rank_plus:String(best.rp),rank_minus:String(best.rm),upper_plus:String(best.up),upper_minus:String(best.um),max_width_ratio:Math.log2(Number(best.m))/Math.log2(Number(D))})}
 // Six-party exact cut-capacity certificate. Edge order AC AM CM DN BC BN CN DM.
 const edges=["AC","AM","CM","DN","BC","BN","CN","DM"],q=[24,12,40,48,24,12,40,48],x=[7,2,5,6,7,2,5,6],sites="ABCDMN";
 const cut=S=>edges.map(e=>Number(S.includes(e[0])!==S.includes(e[1]))),demand=S=>Number(S.includes("A")!==S.includes("B"))+Number(S.includes("C")!==S.includes("D"));
 let cutChecks=0;for(let m=0;m<32;m++){let S="A";for(let j=0;j<5;j++)if(m>>j&1)S+=sites[j+1];if(S.length===6)continue;must(cut(S).reduce((s,v,i)=>s+v*x[i],0)>=9*demand(S),"cut-feasible profile");cutChecks++}
 const cuts=["A","B","ACM","ADM"],weights=[4,4,3,3],ell=edges.map((_,i)=>cuts.reduce((s,C,j)=>s+weights[j]*cut(C)[i],0));must(ell.join(",")==="7,4,3,3,7,4,3,3","cut combination");must(cuts.reduce((s,C,j)=>s+weights[j]*demand(C),0)===20,"cut demand");must(ell.reduce((s,v,i)=>s+q[i]*v*v,0)===4320,"dual norm");must(x.every((v,i)=>24*v===q[i]*ell[i]),"Cauchy equality");for(const C of cuts)must(cut(C).reduce((s,v,i)=>s+v*x[i],0)===9*demand(C),"tight cut");
 const motif={edges,supply_mass_numerators:q,supply_mass_denominator:93,weighted_cuts:cuts,weights,edge_coefficients:ell,equal_demand_widths:"b=c=t",cut_checks:cutChecks,optimal_relaxed_width_numerators:x,optimal_relaxed_width_denominator:9,minimum_supply_energy_over_t_squared:"155/18",minimum_ratio_to_demand_energy:"155/72",common_width_term_log2_lower_per_t:(20-Math.sqrt(11520/31))/14};
 return {schema:"finite-crossing-v1",field:Number(P),normal_product_oracle_checks:normalChecks,paper_crossing:paperCases,elementary_crossing:elementaryCases,threshold_screen:screen,motif};
}
console.log(JSON.stringify(experiment(), null, 2));
