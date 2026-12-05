// Finite exact-shell crossing and restricted path-routing certificate.
function exactShell(){
 const P=2013265921n,mod=x=>(x%P+P)%P,assert=(a,m)=>{if(!a)throw Error(m)};
 const energy=I=>I.reduce((s,i)=>s+2*i+1,0);
 const memo=new Map();
 function states(h){if(h<0)return [];if(!memo.has(h)){const a=[];function walk(i,r,I){a.push(I);for(let j=i;2*j+1<=r;j++)walk(j+1,r-2*j-1,[...I,j])}walk(0,h,[]);memo.set(h,a)}return memo.get(h)}
 const shell=h=>states(h).filter(x=>energy(x)===h);
 function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
 function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,j)=>s+(x===0n?0n:(j%2?-1n:1n)*x*det(A.slice(1).map(a=>a.filter((_,i)=>i!==j)))),0n)}
 const cache=new Map(),key=I=>I.join(",");
 function elem(I,A,B){
  const k=[I,A,B].map(key).join("|");if(cache.has(k))return cache.get(k);
  const c=A.filter(x=>!B.includes(x)),d=B.filter(x=>!A.includes(x)),same=A.filter(x=>B.includes(x)),r=I.length-c.length-d.length;let z=0n;
  if(r>=0&&r%2===0&&r/2<=same.length){
   function rec(at,S){if(S.length===r/2){
    const U=[...c,...S].sort((x,y)=>x-y),V=[...d,...S].sort((x,y)=>x-y),b=[...B];let sign=1n;
    for(let j=V.length-1;j>=0;j--){const i=b.indexOf(V[j]);assert(i>=0,"deletion");if(i%2)sign=-sign;b.splice(i,1)}
    for(let j=U.length-1;j>=0;j--){const i=b.filter(x=>x<U[j]).length;assert(!b.includes(U[j]),"creation");if(i%2)sign=-sign;b.splice(i,0,U[j])}
    assert(key(b)===key(A),"state");
    z+=sign*det(I.map(i=>[...U.map(x=>choose(x,i)),...V.map(x=>choose(-x-1,i))]));return
   }for(let j=at;j<same.length;j++)rec(j+1,[...S,same[j]])}rec(0,[])
  }
  cache.set(k,z);return z
 }
 function inv(x){x=mod(x);assert(x!==0n,"inverse");let z=1n,e=P-2n;while(e){if(e&1n)z=mod(z*x);x=mod(x*x);e>>=1n}return z}
 function reduce(A,invert=false){let M=A.map((r,i)=>[...r.map(mod),...(invert?Array.from({length:A.length},(_,j)=>i===j?1n:0n):[])]),rank=0,n=A[0].length;
  for(let c=0;c<n;c++){let i=M.findIndex((r,k)=>k>=rank&&r[c]!==0n);if(i<0)continue;[M[i],M[rank]]=[M[rank],M[i]];const v=inv(M[rank][c]);M[rank]=M[rank].map(x=>mod(x*v));for(let k=0;k<M.length;k++)if(k!==rank&&M[k][c]){const t=M[k][c];M[k]=M[k].map((x,j)=>mod(x-t*M[rank][j]))}rank++}
  return invert?{rank,B:M.map(x=>x.slice(n))}:{rank}
 }
 let tests=0,integerChecks=0,fieldChecks=0,modeChecks=0;
 function run(H,E,s){
  const I=shell(H),A=shell(E),n=I.length,m=A.length,D=n*m,L=H-1;
  const C=I.map(a=>I.map(b=>a.length===b.length?((a.length*(a.length-1)/2+a.reduce((s,i)=>s+i,0))%2?-1n:1n)*det(a.map(i=>b.map(j=>choose(i+j,i)))):0n));
  const {rank,B}=reduce(C,true);assert(rank===n,"noninvertible shell pairing");
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)assert(mod(B[i].reduce((s,v,k)=>s+v*C[k][j],0n))===BigInt(i===j),"pairing inverse");
  const z=l=>(l%2?-1n:1n)*choose(L,l);
  function factor(plus){
   const gammas=states(E+H+2*(plus?s:-s));
   const live=[];let assigned=0;
   for(const g of gammas){
    let l=plus?(E+H+2*s-energy(g))/2:(energy(g)-E+H+2*s)/2;
    if(!Number.isInteger(l)||l<0||l>L)continue;assigned++;
    const u=I.flatMap(i=>A.map(a=>z(l)*(plus?elem(i,a,g):elem(i,g,a))));
    const v=I.flatMap(i=>A.map(a=>(plus||H%2?1n:-1n)*(plus?elem(i,g,a):elem(i,a,g))));
    if(u.some(x=>x)&&v.some(x=>x))live.push([u,v]);
   }
   const mat=Array.from({length:D},()=>Array(D).fill(0n));
   for(const [u,v] of live)for(let i=0;i<D;i++)if(u[i])for(let j=0;j<D;j++)if(v[j])mat[i][j]+=u[i]*v[j];
   if(H<=16&&E<=16){
    let w=Array.from({length:D},()=>Array(D).fill(0n));
    for(let l=0;l<=L;l++){let e=plus?E+H+2*s-2*l:E-H-2*s+2*l;for(const g of shell(e))for(let i=0;i<D;i++)for(let j=0;j<D;j++){
     const x=I[Math.floor(i/m)],a=A[i%m],y=I[Math.floor(j/m)],b=A[j%m];
     w[i][j]+=z(l)*(plus?elem(x,a,g)*elem(y,g,b):(H%2?1n:-1n)*elem(x,g,a)*elem(y,b,g));
    }}
    for(let i=0;i<D;i++)for(let j=0;j<D;j++){assert(w[i][j]===mat[i][j],"mode merging");modeChecks++}
   }
   const pre=mat.map((r,idx)=>r.map((_,j)=>mod(B[Math.floor(idx/m)].reduce((t,v,k)=>t+v*mat[k*m+idx%m][j],0n))));
   return {mat,pre,raw_modes_times_states:(L+1)*gammas.length,state_bound:gammas.length,assigned,live:live.length,rank:reduce(pre).rank}
  }
  const U=factor(true),V=factor(false);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let a=0;a<m;a++)for(let b=0;b<m;b++){
   assert(U.mat[i*m+a][j*m+b]+V.mat[i*m+b][j*m+a]===(a===b?C[i][j]:0n),"integer shell identity");integerChecks++;
   assert(mod(U.pre[i*m+a][j*m+b]+V.pre[i*m+b][j*m+a])===BigInt(i===j&&a===b),"field identity");fieldChecks++;
  }
  const clean=({mat,pre,...rest})=>rest;tests++;
  return {H2:H,E2:E,shift:s,n,m,full_cut_rank:D,plus:clean(U),minus:clean(V)}
 }
 const cases=[[8,8,0],[12,12,0],[16,16,0],[20,20,0],[24,24,0],[16,12,-1],[12,16,1]].map(x=>run(...x));
 const cap=2048,f=Array(cap+1).fill(0n);f[0]=1n;
 for(let j=1;j<=cap;j+=2)for(let k=cap;k>=j;k--)f[k]+=f[k-j];
 let s=0n;const Q=f.map(x=>s+=x);
 const first=f.findIndex((v,h)=>h>0&&h%2===0&&2*h<=cap&&v*v>Q[2*h]);
 const recurrence=[];
 for(const n of [2n,4n,8n,16n,32n,64n,256n,1024n,65536n]){
  let r=n;const levels=[];for(let l=1;l<=3;l++){let h=f.findIndex((v,h)=>h>0&&h%2===0&&2*h<=cap&&v>=r);if(h<0)break;r=Q[2*h];const direct=n**BigInt(2**l),cuts=2n**BigInt(2**l-1);levels.push({level:l,H2:h,rank_bound:String(r),direct_cut_rank:String(direct),cuts:String(cuts),all_cut_rank_slots:String(r*cuts)})}recurrence.push({n:String(n),levels})
 }
 // Exact dual witness for the restricted two-center path-routing model.
 const sites="ABCDMN",edges=["AC","AM","CM","DN","BC","BN","CN","DM"],q=[24,12,40,48,24,12,40,48],w=[60,35,25,25,55,45,24,24];
 const d=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>i===j?0:100000));
 for(let i=0;i<8;i++){const [a,b]=[...edges[i]].map(v=>sites.indexOf(v));d[a][b]=d[b][a]=w[i]}
 for(let k=0;k<6;k++)for(let i=0;i<6;i++)for(let j=0;j<6;j++)d[i][j]=Math.min(d[i][j],d[i][k]+d[k][j]);
 const placements=[];for(let i=0;i<6;i++)for(let j=0;j<6;j++)placements.push({centers:sites[i]+sites[j],weighted_width_numerator:5*(d[0][i]+d[2][i]+d[1][j]+d[3][j])+7*d[i][j]});
 const min=Math.min(...placements.map(x=>x.weighted_width_numerator)),den=q.reduce((s,v,i)=>s+v*w[i]**2,0);
 const numerator=93*min*min,denominator=100*den;
 assert(min===818&&numerator>2*denominator,"routing certificate");
 const motif={edges,mass_numerators:q,mass_denominator:93,edge_prices:w,shortest_distances:d,rank_width_floor:"7/5",placements,minimum_weighted_width_numerator:min,minimum_weighted_width_denominator:5,lower_energy_ratio_numerator:numerator,lower_energy_ratio_denominator:denominator,lower_energy_ratio:numerator/denominator};
 return {schema:"exact-shell-crossing-v1",field:Number(P),tests,integerChecks,fieldChecks,modeChecks,cases,screen:{first_equal_even_shell_raw_rank_win:first,dimension:first>=0?String(f[first]):null,state_bound:first>=0?String(Q[2*first]):null,recurrence},motif};
}
console.log(JSON.stringify(exactShell(), null, 2));
