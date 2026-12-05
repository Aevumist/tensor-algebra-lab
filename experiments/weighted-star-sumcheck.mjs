// Exact weighted synthetic sumcheck; no proof protocol or timings.
import { study } from './persistent-star-sumcheck.mjs';
function weightedStudy(study,ext){
 const K=study(ext,true),{P,edges,must,prod,size,ct,total,same,sameVec,ad,su,mu,ra,rs,rm,rnd,rndExt,fixture,perm,axes,trees,dimsOf,runTree,contains,crossPlan,crossResponse,perms,split,bind,chronology,typedMMplan}=K;
 const A=t=>t?4:1,M=(a,b)=>a&&b?31:a||b?4:1;
 const union=(T,mask)=>T.some((x,v)=>x&&(mask>>v&1)),costMM=(r,k,s,a,b)=>typedMMplan(r,k,s,a,b).base,acc=()=>total(K.readLow());
 const random=()=>ext?rndExt():rnd(),asField=x=>ext?[x,0,0,0]:x,clone=f=>f.map(t=>({a:t.a.slice(),x:t.x.slice()}));
 function treeCost(t,d,T){if(!t.l)return 0;const z=dimsOf(axes(t.l.m),axes(t.r.m),d);return treeCost(t.l,d,T)+treeCost(t.r,d,T)+costMM(z.r,z.k,z.s,union(T,t.l.m),union(T,t.r.m))}
 function bestTree(mask,d,T,required=0){let best=null;for(let t of trees(mask))if(!required||contains(t,required)){let c=treeCost(t,d,T);if(!best||c<best.cost)best={t,cost:c}}return best}
 function place(d,T,excluded,stable=0,queries=1){
  const es=edges.map((_,e)=>d[e]>1&&!(excluded&(1<<e))?e:-1).filter(e=>e>=0);
  let out=[];
  for(let m=0;m<2**es.length;m++){let tags=T.slice(),cost=0,assign=[];for(let j=0;j<es.length;j++){let e=es[j],v=edges[e][m>>j&1];cost+=size(axes(1<<v),d)*M(tags[v],ext)*(stable>>v&1?1:queries);tags[v]=tags[v]||ext;assign.push([e,v])}out.push({assign,tags,cost})}
  return out
 }
 function scale(t,e,d,W,c){let s=size(t.a.slice(t.a.indexOf(e)+1),d);return {a:t.a,x:t.x.map((x,i)=>mu(x,W[e][Math.floor(i/s)%d[e]],c))}}
 function weightedFactors(f,d,W,p,c,stable=0,prev=null){const z=f.slice();if(prev)for(let v=0;v<4;v++)if(stable>>v&1)z[v]=prev[v];for(let [e,v] of p.assign){if(prev&&(stable>>v&1))continue;z[v]=scale(z[v],e,d,W,c)}return z}
 function directScalar(d,T){let best=null;for(let p of place(d,T,0)){let t=bestTree(15,d,p.tags),cost=p.cost+t.cost;if(!best||cost<best.cost)best={p,t:t.t,cost}}return best}
 function directPair(d,T,vary){let stable=15^vary,best=null;for(let p of place(d,T,0,stable,2)){let t=bestTree(15,d,p.tags),u=bestTree(15,d,p.tags,stable),s=bestTree(stable,d,p.tags);let shared=2*u.cost-s.cost,unshared=2*t.cost,chosen=shared<unshared?u:t,cost=p.cost+Math.min(shared,unshared);if(!best||cost<best.cost)best={p,t:chosen.t,stable,cost,share:shared<unshared}}return best}
 function crossTyped(d,T,order){
  const x=crossPlan(d,order),{n,l,a,b,c,e,r}=x,[vA,vB,vC,vD]=order,B=T[vB],F=T[vC],D=T[vD],V=F||D,H=B||V,W=B||F,q=r*(r-1)/2;
  const m1=costMM(b,c,e,F,D),m2=costMM(a,b,e,B,V),m3=costMM(a,b,c,B,F),m4=costMM(a,c,e,W,D),left=m3+m4,right=m1+m2;
  x.left=left<=right;
  let cost=(r+q)*m1+(q+r)*m2+r*(m3+m4);
  cost+=q*(b*c*A(F)+c*e*A(D)+4*b*e*A(V)+a*b*A(B))+r*b*e*A(V);
  cost+=(Math.max(r-2,0)*r+(r>1?r:0)+r*(l-r)+(n-r)*(l-1)+r)*a*e*A(H)+(r-1)*a*c*A(W);
  cost+=(n*l-r*r)*Math.min(left,right);return {x,cost}
 }
 function bestResponse(center,d,T,cross){
  const open=edges.reduce((m,e,i)=>m|(e.includes(center)?1<<i:0),0);let best=null;
  for(let p of place(d,T,open)){
   let t=bestTree(15^(1<<center),d,p.tags),H=union(p.tags,15^(1<<center)),cost=p.cost+t.cost;
   if(!best||cost<best.cost)best={route:"direct",center,p,t:t.t,H,cost};
   if(cross)for(let tail of perms([0,1,2,3].filter(v=>v!==center))){let z=crossTyped(d,p.tags,[center,...tail]),cost=p.cost+z.cost;if(cost<best.cost)best={route:"cross",center,p,x:z.x,H,cost}}
  }return best
 }
 function response(p,f,d,W,c){let z=weightedFactors(f,d,W,p.p,c),h=p.route==="direct"?runTree(p.t,z,d,c):crossResponse(p.x,z,d,c);return {a:f[p.center].a,x:perm(h,f[p.center].a,d)}}
 // Open weights are reduced only when querying, never bound into the response.
 function dotCost(a,d,t,u){let n=size(a,d),cost=n*M(t,u),v=t||u;for(let e of a.slice().sort((x,y)=>d[y]-d[x]||x-y)){if(d[e]===1)continue;cost+=n*M(v,ext);v=v||ext;cost+=(n-n/d[e])*A(v);n/=d[e]}return cost}
 function wdot(x,y,d,W,c){let a=x.a.slice(),z=x.x.map((v,i)=>mu(v,y.x[i],c));for(let e of a.slice().sort((x,y)=>d[y]-d[x]||x-y)){if(d[e]===1){a=a.filter(v=>v!==e);continue}const at=a.indexOf(e),stride=size(a.slice(at+1),d),n=z.length/d[e],out=new Array(n);
  for(let i=0;i<n;i++){let k=Math.floor(i/stride)*d[e]*stride+i%stride;let v=mu(z[k],W[e][0],c);for(let j=1;j<d[e];j++)v=ad(v,mu(z[k+j*stride],W[e][j],c),c);out[i]=v}z=out;a.splice(at,1)
 }must(z.length===1,"weighted dot");return z[0]}
 function sbCost(n,t){return n*(2*A(t)+M(t,ext))}
 function plan(d,order,allowCross){
  const {r,ds}=chronology(d,order),N=r.length,T=Array.from({length:N+1},()=>[false,false,false,false]);
  for(let i=0;i<N;i++){T[i+1]=T[i].slice();for(let v of edges[r[i]])T[i+1][v]=T[i+1][v]||ext}
  const initial=directScalar(d,T[0]),dp=new Array(N+1);dp[N]={cost:0,steps:[]};
  for(let i=N-1;i>=0;i--){let e=r[i],[a,b]=edges[e],d1=ds[i+1],u=size(axes(1<<a),d1),v=size(axes(1<<b),d1),pair=directPair(d1,T[i],(1<<a)|(1<<b)),cost=pair.cost+sbCost(u,T[i][a])+sbCost(v,T[i][b])+(i===0?initial.cost:0);
   let best={cost:cost+dp[i+1].cost,steps:[{kind:"round",start:i,end:i+1,pair,cost},...dp[i+1].steps]};
   for(let center of [a,b]){
    const p=bestResponse(center,ds[i],T[i],allowCross),ax=axes(1<<center);let h=p.H,run=p.cost+(i===0?dotCost(ax,ds[i],T[i][center],h):0);
    for(let j=i;j<N&&edges[r[j]].includes(center);j++){let neighbor=edges[r[j]].find(v=>v!==center),n=size(ax,ds[j+1]),m=size(axes(1<<neighbor),ds[j+1]);
     run+=sbCost(n,T[j][center])+sbCost(m,T[j][neighbor])+n*A(h)+2*dotCost(ax,ds[j+1],T[j][center],h);
     let cost=run,totalCost=cost+dp[j+1].cost;
     if(totalCost<best.cost)best={cost:totalCost,steps:[{kind:"star",start:i,end:j+1,p,cost},...dp[j+1].steps]};
     run+=n*(M(h,ext)+A(h));h=h||ext
    }
   }dp[i]=best
  }return {...dp[0],r,ds,initial}
 }
 function pow(x,e,c){let z=1;while(e){if(e&1n)z=mu(z,x,c);e>>=1n;if(e)x=mu(x,x,c)}return z}
 function setup(d,r,z,c){
  const bits=Array.from({length:6},()=>[]),weights=Array.from({length:6},()=>({1:[1]}));
  const anchors=z.map((x,i)=>{bits[r[i]].push(x);let a=su(1,x,c),b=x,anchor=same(b,0)?1:0;return {a,b,anchor,den:anchor?a:b}});
  for(let e=0;e<6;e++){let v=[1];for(let j=bits[e].length-1;j>=0;j--){let x=bits[e][j],u=[];for(let a of v){let b=mu(a,x,c);u.push(su(a,b,c),b)}v=u;weights[e][v.length]=v}must(v.length===d[e],"suffix table")}
  const ids=anchors.map((a,i)=>same(a.den,1)?-1:i).filter(i=>i>=0);let ps=[1];for(let i of ids)ps.push(mu(ps.at(-1),anchors[i].den,c));
  if(ids.length){let inv=pow(ps.at(-1),BigInt(P)**BigInt(ext?4:1)-2n,c);for(let j=ids.length-1;j>=0;j--){let i=ids[j];anchors[i].inv=mu(ps[j],inv,c);inv=mu(inv,anchors[i].den,c)}}
  for(let a of anchors){if(a.inv===undefined)a.inv=a.den;must(same(rm(a.inv,a.den),1),"anchor inverse")}
  return {anchors,weights,words:weights.reduce((s,a)=>s+Object.values(a).reduce((s,v)=>s+v.length,0),0)}
 }
 const Wfor=(S,d)=>d.map((x,e)=>S.weights[e][x]);
 function high(t,e,d){let j=t.a.indexOf(e),s=size(t.a.slice(j+1),d);return {a:t.a,x:Array.from({length:t.x.length/2},(_,i)=>t.x[Math.floor(i/s)*2*s+i%s+s])}}
 function msg(h,c2,claim,prefix,r,a,c){
  let h0,h1;if(a.anchor===0){h0=h;h1=mu(su(claim,mu(a.a,h,c),c),a.inv,c)}else{h1=h;h0=mu(su(claim,mu(a.b,h,c),c),a.inv,c)}
  let b=su(su(h1,h0,c),c2,c),delta=su(a.b,a.a,c);
  const hAt=x=>ad(h0,mu(x,ad(b,mu(x,c2,c),c),c),c),eq=x=>ad(a.a,mu(delta,x,c),c);
  const p0=mu(prefix,mu(a.a,h0,c),c),p1=mu(prefix,mu(a.b,h1,c),c),p2=mu(prefix,mu(eq(2),hAt(2),c),c),p3=mu(prefix,mu(eq(3),hAt(3),c),c),next=hAt(r),np=mu(prefix,eq(r),c),weightedNext=mu(np,next,c);
  must(same(ra(p0,p1),rm(prefix,claim)),"weighted consistency");return {values:[p0,p1,p2,p3,weightedNext],next,np}
 }
 function run(p,f,z,ch){
  K.resetLow();const c=ct(),S=setup(p.ds[0],p.r,z,c),setupCost=acc();let structural=0,messageCost=0,claim=null,initial=null,prefix=1,messages=[],trace=[],factors=clone(f);
  for(let step of p.steps){let before=acc(),H=null;if(step.kind==="star")H=response(step.p,factors,p.ds[step.start],Wfor(S,p.ds[step.start]),c);
   if(step.start===0){claim=step.kind==="star"?wdot(factors[step.p.center],H,p.ds[0],Wfor(S,p.ds[0]),c):runTree(p.initial.t,weightedFactors(factors,p.ds[0],Wfor(S,p.ds[0]),p.initial.p,c),p.ds[0],c).x[0];initial=claim}
   let local=acc()-before;
   for(let i=step.start;i<step.end;i++){
    let start=acc(),e=p.r[i],d=p.ds[i],d1=p.ds[i+1],W=Wfor(S,d1),[a,b]=edges[e],sa=split(factors[a],e,d,c),sb=split(factors[b],e,d,c),anchor=S.anchors[i].anchor,qa=anchor?high(factors[a],e,d):sa.lo,qb=anchor?high(factors[b],e,d):sb.lo,h,c2;
    if(step.kind==="round"){const f0=factors.slice(),fq=factors.slice();f0[a]=qa;f0[b]=qb;fq[a]=sa.delta;fq[b]=sb.delta;let x=weightedFactors(f0,d1,W,step.pair.p,c),y=weightedFactors(fq,d1,W,step.pair.p,c,step.pair.stable,x),memo=new Map();
     h=runTree(step.pair.t,x,d1,c,step.pair.share?step.pair.stable:0,memo).x[0];c2=runTree(step.pair.t,y,d1,c,step.pair.share?step.pair.stable:0,memo).x[0]
    }else{const sh=split(H,e,d,c),s=step.p.center===a?sa:sb,q=step.p.center===a?qa:qb;
     h=wdot(q,anchor?high(H,e,d):sh.lo,d1,W,c);c2=wdot(s.delta,sh.delta,d1,W,c);if(i+1<step.end)H=bind(sh,ch[i],c)
    }
    factors[a]=bind(sa,ch[i],c);factors[b]=bind(sb,ch[i],c);
    local+=acc()-start;let mstart=acc(),v=msg(h,c2,claim,prefix,ch[i],S.anchors[i],c);messages.push(v.values);claim=v.next;prefix=v.np;messageCost+=acc()-mstart
   }
   must(local===step.cost,"typed route ledger "+JSON.stringify({ext,kind:step.kind,route:step.p?.route,start:step.start,end:step.end,actual:local,expected:step.cost}));
   structural+=local;trace.push({kind:step.kind,route:step.p?.route??"weighted_pair",center:step.p?.center,start:step.start,end:step.end,cost:local,weight_placement:step.p?.p.assign??step.pair?.p.assign})
  }
  let final=factors.reduce((s,t)=>rm(s,t.x[0]),1);must(same(final,claim)&&same(rm(prefix,final),messages.at(-1)[4]),"final weighted relation");
  must(structural===p.cost&&acc()===structural+setupCost+messageCost,"complete ledger");
  return {initial,messages,final,weightedFinal:rm(prefix,final),base:K.readLow(),base_logical:acc(),structural,setup:setupCost,message:messageCost,weight_entries:S.words,trace}
 }
 function rb(t,e,d,r){if(!t.a.includes(e))return t;const j=t.a.indexOf(e),s=size(t.a.slice(j+1),d),n=t.x.length/2;return {a:t.a,x:Array.from({length:n},(_,i)=>{let k=Math.floor(i/s)*2*s+i%s;return ra(rm(t.x[k],rs(1,r)),rm(t.x[k+s],r))})}}
 function brute(f,d,remaining,prefix){let z=0;for(let flat=0;flat<prod(d);flat++){let x=flat,idx=[];for(let e=5;e>=0;e--){idx[e]=x%d[e];x=Math.floor(x/d[e])}let v=prefix;for(let t of f){let k=t.a.reduce((a,e)=>a*d[e]+idx[e],0);v=rm(v,t.x[k])}for(let e=0;e<6;e++)for(let j=0;j<remaining[e].length;j++)v=rm(v,idx[e]>>j&1?remaining[e][j]:rs(1,remaining[e][j]));z=ra(z,v)}return z}
 function checkOracle(p,f,z,ch,result){let rem=Array.from({length:6},()=>[]);for(let i=0;i<p.r.length;i++)rem[p.r[i]].push(z[i]);let prefix=1;must(same(brute(f,p.ds[0],rem,prefix),result.initial),"initial oracle");
  for(let i=0;i<p.r.length;i++){let e=p.r[i],w=rem[e].shift();const evaluate=t=>{let q=ra(rm(rs(1,w),rs(1,t)),rm(w,t));return brute(f.map(x=>rb(x,e,p.ds[i],t)),p.ds[i+1],rem,rm(prefix,q))};
   must(sameVec([0,1,2,3,ch[i]].map(evaluate),result.messages[i]),"round oracle "+i);prefix=rm(prefix,ra(rm(rs(1,w),rs(1,ch[i])),rm(w,ch[i])));f=f.map(x=>rb(x,e,p.ds[i],ch[i]))
  }
 }
 let matrixChecks=0;for(let a of [false,true])for(let b of [false,true])if(ext||!a&&!b)for(let [r,k,s] of [[1,1,1],[2,4,8],[4,8,4],[8,8,8],[16,16,16]]){let x=Array.from({length:r*k},()=>a?rndExt():rnd()),y=Array.from({length:k*s},()=>b?rndExt():rnd());K.resetLow();let z=K.mm(x,y,r,k,s,ct()),cost=acc();must(cost===costMM(r,k,s,a,b),"typed matrix ledger "+JSON.stringify({a,b,r,k,s,cost,want:costMM(r,k,s,a,b)}));let want=Array.from({length:r*s},(_,i)=>{let j=Math.floor(i/s),l=i%s,v=0;for(let h=0;h<k;h++)v=ra(v,rm(x[j*k+h],y[h*s+l]));return v});must(sameVec(z,want),"typed matrix oracle");matrixChecks++}
 const profiles=[{d:Array(6).fill(2),order:"star",boundary:true},{d:Array(6).fill(2),order:"interleaved",boundary:false},{d:Array(6).fill(4),order:"star",boundary:false},{d:Array(6).fill(8),order:"star",boundary:false},{d:Array(6).fill(8),order:"interleaved",boundary:false},{d:Array(6).fill(16),order:"star",boundary:false},{d:[8,16,8,8,16,8],order:"star",boundary:false},{d:[16,8,16,16,8,16],order:"star",boundary:false}];
 let rows=[],oracleRounds=0,runs=0;
 for(let {d,order,boundary} of profiles){let f=fixture(d),p=plan(d,order,false),q=plan(d,order,true),z=p.r.map((_,i)=>boundary&&i<3?asField([0,1,Math.floor((P+1)/2)][i]):random()),ch=p.r.map((_,i)=>boundary&&i===0?asField(1):random());let a=run(p,f,z,ch),b=run(q,f,z,ch);runs+=2;must(same(a.initial,b.initial)&&same(a.final,b.final)&&a.messages.every((m,i)=>sameVec(m,b.messages[i])),"weighted candidate mismatch");
  if(prod(d)<=4096){checkOracle(p,f,z,ch,a);oracleRounds+=p.r.length}const compact=({initial,messages,final,weightedFinal,...r})=>r;
  rows.push({d,order,boundary,rounds:p.r.length,direct:compact(a),crossing:compact(b),saving:1-b.base_logical/a.base_logical})
 }return {schema:"weighted-star-sumcheck-v1",field:P,challenge_field:ext?"Fp4":"Fp",checks:{matrix:matrixChecks,complete_runs:runs,independent_rounds:oracleRounds},rows}
}
const base=weightedStudy(study,false),mixed_extension=weightedStudy(study,true);
console.log(JSON.stringify({schema:'weighted-star-sumcheck-study-v1',base,mixed_extension},null,2));
