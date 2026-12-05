// Importable arithmetic kernels plus the original standalone experiment.
import { pathToFileURL } from 'node:url';
// Exact synthetic sumcheck arithmetic; no transcript, commitments, proof or timing.
export function study(extension=false,library=false){
 const P=2013265921,BASE=32768,edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],eid=(a,b)=>edges.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
 const must=(x,m)=>{if(!x)throw Error(m)};
 const prod=a=>a.reduce((s,v)=>s*v,1),size=(a,d)=>prod(a.map(i=>d[i])),total=c=>c.mul+c.add,ct=()=>({mul:0,add:0}),plus=(a,b)=>({mul:a.mul+b.mul,add:a.add+b.add}),times=(a,n)=>({mul:a.mul*n,add:a.add*n}),minus=(a,b)=>({mul:a.mul-b.mul,add:a.add-b.add});
 let low=ct();
 const scalar=x=>typeof x==="number",embed=x=>scalar(x)?[x,0,0,0]:x;
 const same=(a,b)=>scalar(a)&&scalar(b)?a===b:embed(a).every((x,i)=>x===embed(b)[i]);
 const sameVec=(a,b)=>a.length===b.length&&a.every((x,i)=>same(x,b[i]));
 function ba(a,b){low.add++;let x=a+b;return x>=P?x-P:x}
 function bs(a,b){low.add++;return a>=b?a-b:a+P-b}
 // Both intermediate integers are < 2^48, so this split product is exact
 // in binary64. Independent BigInt checks below do not use this formula.
 function bm(a,b){low.mul++;return ((Math.floor(a/BASE)*b%P)*BASE+(a%BASE)*b)%P}
 function ad(a,b,c){c.add++;if(scalar(a)&&scalar(b))return ba(a,b);if(scalar(a))return [ba(a,b[0]),b[1],b[2],b[3]];if(scalar(b))return [ba(a[0],b),a[1],a[2],a[3]];return a.map((x,i)=>ba(x,b[i]))}
 function su(a,b,c){c.add++;if(scalar(a)&&scalar(b))return bs(a,b);if(scalar(a))return [bs(a,b[0]),bs(0,b[1]),bs(0,b[2]),bs(0,b[3])];if(scalar(b))return [bs(a[0],b),a[1],a[2],a[3]];return a.map((x,i)=>bs(x,b[i]))}
 function mu(a,b,c){c.mul++;if(scalar(a)&&scalar(b))return bm(a,b);if(scalar(a))return b.map(x=>bm(a,x));if(scalar(b))return a.map(x=>bm(x,b));const t=(i,j)=>bm(a[i],b[j]),wrap=x=>bm(P-11,x);
  return [ba(t(0,0),wrap(ba(ba(t(1,3),t(2,2)),t(3,1)))),ba(ba(t(0,1),t(1,0)),wrap(ba(t(2,3),t(3,2)))),ba(ba(ba(t(0,2),t(1,1)),t(2,0)),wrap(t(3,3))),ba(ba(ba(t(0,3),t(1,2)),t(2,1)),t(3,0))]
 }
 const bp=BigInt(P),mod=x=>Number((x%bp+bp)%bp);
 function ra(a,b){if(scalar(a)&&scalar(b))return mod(BigInt(a)+BigInt(b));return embed(a).map((x,i)=>mod(BigInt(x)+BigInt(embed(b)[i])))}
 function rs(a,b){if(scalar(a)&&scalar(b))return mod(BigInt(a)-BigInt(b));return embed(a).map((x,i)=>mod(BigInt(x)-BigInt(embed(b)[i])))}
 function rm(a,b){if(scalar(a)&&scalar(b))return mod(BigInt(a)*BigInt(b));const x=embed(a),y=embed(b),z=[0n,0n,0n,0n];for(let i=0;i<4;i++)for(let j=0;j<4;j++)z[(i+j)%4]+=BigInt(x[i])*BigInt(y[j])*(i+j>=4?-11n:1n);return z.map(mod)}
 const va=(a,b,c,sub=false)=>a.map((v,i)=>sub?su(v,b[i],c):ad(v,b[i],c));
 function dot(a,b,c){must(a.length===b.length&&a.length>0,"dot");let z=mu(a[0],b[0],c);for(let i=1;i<a.length;i++)z=ad(z,mu(a[i],b[i],c),c);return z}
 const dc=n=>({mul:n,add:n-1});
 let rng=7n;function rnd(){rng=(rng*6364136223846793005n+1442695040888963407n)&((1n<<64n)-1n);return Number(rng%bp)}
 const rndExt=()=>Array.from({length:4},rnd);
 const fieldcheck=ct();let fieldCases=0;if(!library)for(let i=0;i<4096;i++){let a=i<4?[0,1,P-2,P-1][i]:rnd(),b=i<4?P-1:rnd();must(same(mu(a,b,fieldcheck),rm(a,b)),"exact modular product");fieldCases++}
 let extensionCases=0;if(extension&&!library){for(let i=0;i<128;i++){let a=i%4===0?rnd():i%4===1?[P-1,P-1,P-1,P-1]:rndExt(),b=i%4===2?rnd():rndExt();for(const [f,g] of [[ad,ra],[su,rs],[mu,rm]]){must(same(f(a,b,fieldcheck),g(a,b)),"extension primitive");extensionCases++}}}
 const mmcache=new Map();
 function squareCost(t,l){if(t===l)return {mul:t**3,add:t*t*(t-1)};let x=squareCost(t/2,l);return {mul:7*x.mul,add:7*x.add+15*(t/2)**2}}
 function mmplan(r,k,s){const key=[r,k,s].join();if(mmcache.has(key))return mmcache.get(key);let best={r,k,s,t:0,l:0,c:{mul:r*k*s,add:r*s*(k-1)}};for(let t=2;t<=Math.min(r,k,s)&&r%t===0&&k%t===0&&s%t===0;t*=2)for(let l=1;l<t;l*=2){let c=times(squareCost(t,l),(r/t)*(k/t)*(s/t));c.add+=r*s*(k/t-1);if(total(c)<total(best.c))best={r,k,s,t,l,c}}mmcache.set(key,best);return best}
 function school(a,b,r,k,s,c){const out=new Array(r*s);for(let i=0;i<r;i++)for(let j=0;j<s;j++){let z=mu(a[i*k],b[j],c);for(let h=1;h<k;h++)z=ad(z,mu(a[i*k+h],b[h*s+j],c),c);out[i*s+j]=z}return out}
 function winograd(a,b,t,l,c){if(t===l)return school(a,b,t,t,t,c);const h=t/2,block=(a,r,s)=>Array.from({length:h*h},(_,i)=>a[(r*h+Math.floor(i/h))*t+s*h+i%h]),[a0,a1,a2,a3]=[block(a,0,0),block(a,0,1),block(a,1,0),block(a,1,1)],[b0,b1,b2,b3]=[block(b,0,0),block(b,0,1),block(b,1,0),block(b,1,1)],A=(a,b)=>va(a,b,c),S=(a,b)=>va(a,b,c,true),M=(a,b)=>winograd(a,b,h,l,c);
  const s1=A(a2,a3),s2=S(s1,a0),s3=S(a0,a2),s4=S(a1,s2),t1=S(b1,b0),t2=S(b3,t1),t3=S(b3,b1),t4=S(t2,b2);
  const p1=M(a0,b0),p2=M(a1,b2),p3=M(s4,b3),p4=M(a3,t4),p5=M(s1,t1),p6=M(s2,t2),p7=M(s3,t3);
  const u1=A(p1,p2),u2=A(p1,p6),u3=A(u2,p7),u4=A(u2,p5),u5=A(u4,p3),u6=S(u3,p4),u7=A(u3,p5),z=[u1,u5,u6,u7];
  return Array.from({length:t*t},(_,i)=>z[2*Number(Math.floor(i/t)>=h)+Number(i%t>=h)][(Math.floor(i/t)%h)*h+i%h])
 }

 // Select by all underlying base primitives for homogeneous operands.
 // The historical standalone experiment retains its original planner.
 const typedCache=new Map(),ma=(a,b)=>a&&b?31:a||b?4:1,aa=a=>a?4:1;
 function typedMMplan(r,k,s,a,b){
  const key=[r,k,s,+a,+b].join();if(typedCache.has(key))return typedCache.get(key);
  const out=a||b,cost=(r,k,s)=>r*k*s*ma(a,b)+r*s*(k-1)*aa(out);
  let best={r,k,s,t:0,l:0,base:cost(r,k,s)};
  function sq(t,l){return t===l?cost(t,t,t):7*sq(t/2,l)+(4*aa(a)+4*aa(b)+7*aa(out))*(t/2)**2}
  for(let t=2;t<=Math.min(r,k,s)&&r%t===0&&k%t===0&&s%t===0;t*=2)for(let l=1;l<t;l*=2){
   const base=sq(t,l)*(r/t)*(k/t)*(s/t)+r*s*(k/t-1)*aa(out);
   if(base<best.base)best={r,k,s,t,l,base};
  }
  typedCache.set(key,best);return best
 }
 function mm(a,b,r,k,s,c){const p=library?typedMMplan(r,k,s,!scalar(a[0]),!scalar(b[0])):mmplan(r,k,s);must(a.length===r*k&&b.length===k*s,"mm dims");if(!p.t)return school(a,b,r,k,s,c);const t=p.t,z=new Array(r*s),block=(a,ld,i,j)=>Array.from({length:t*t},(_,x)=>a[(i+Math.floor(x/t))*ld+j+x%t]);for(let i=0;i<r;i+=t)for(let j=0;j<s;j+=t){let acc=null;for(let h=0;h<k;h+=t){let v=winograd(block(a,k,i,h),block(b,s,h,j),t,p.l,c);acc=acc?va(acc,v,c):v}for(let x=0;x<t*t;x++)z[(i+Math.floor(x/t))*s+j+x%t]=acc[x]}return z}
 let matrixChecks=0;if(!library)for(const r of [1,2,4,8,16])for(const k of [1,2,4,8,16])for(const s of [1,2,4,8,16]){let a=Array.from({length:r*k},(_,i)=>extension&&i%3===0?rndExt():rnd()),b=Array.from({length:k*s},(_,i)=>extension&&i%2===0?rndExt():rnd()),c=ct(),x=mm(a,b,r,k,s,c),y=school(a,b,r,k,s,ct());must(sameVec(x,y)&&JSON.stringify(c)===JSON.stringify(mmplan(r,k,s).c),"matrix oracle/ledger");matrixChecks++}
 function axes(mask){return edges.map(([a,b],i)=>Boolean(mask&(1<<a))!==Boolean(mask&(1<<b))?i:-1).filter(i=>i>=0)}
 const fixture=d=>[0,1,2,3].map(v=>{let a=axes(1<<v);return {a,x:Array.from({length:size(a,d)},rnd)}});
 function perm(t,order,d){must(t.a.length===order.length&&order.every(i=>t.a.includes(i)),"permutation");if(t.a.every((v,i)=>v===order[i]))return t.x;const str=new Map();let z=1;for(let i=t.a.length-1;i>=0;i--){str.set(t.a[i],z);z*=d[t.a[i]]}return Array.from({length:t.x.length},(_,k)=>{let j=0;for(let i=order.length-1;i>=0;i--){let e=order[i];j+=(k%d[e])*str.get(e);k=Math.floor(k/d[e])}return t.x[j]})}
 const cacheTrees=new Map();
 function trees(mask){if(cacheTrees.has(mask))return cacheTrees.get(mask);let r=[];if(!(mask&(mask-1)))r=[{m:mask,v:Math.log2(mask),key:String(Math.log2(mask))}];else{let first=mask&-mask;for(let a=(mask-1)&mask;a>0;a=(a-1)&mask)if(a&first){let b=mask^a;if(!b)continue;for(let l of trees(a))for(let r0 of trees(b))r.push({m:mask,l,r:r0,key:"("+l.key+r0.key+")"})}}cacheTrees.set(mask,r);return r}
 function dimsOf(a,b,d){const h=a.filter(e=>b.includes(e)),u=a.filter(e=>!h.includes(e)),v=b.filter(e=>!h.includes(e));return {h,u,v,r:size(u,d),k:size(h,d),s:size(v,d)}}
 function tc(t,d){if(!t.l)return ct();const z=dimsOf(axes(t.l.m),axes(t.r.m),d);return plus(plus(tc(t.l,d),tc(t.r,d)),mmplan(z.r,z.k,z.s).c)}
 function runTree(t,f,d,c,stable=0,memo=new Map()){if(!t.l)return f[t.v];const can=(t.m&~stable)===0;if(can&&memo.has(t.key))return memo.get(t.key);const l=runTree(t.l,f,d,c,stable,memo),r=runTree(t.r,f,d,c,stable,memo),z=dimsOf(l.a,r.a,d),x={a:[...z.u,...z.v],x:mm(perm(l,[...z.u,...z.h],d),perm(r,[...z.h,...z.v],d),z.r,z.k,z.s,c)};if(can)memo.set(t.key,x);return x}
 function bestTree(mask,d){return trees(mask).map(t=>({t,c:tc(t,d)})).sort((a,b)=>total(a.c)-total(b.c))[0]}
 function contains(t,m){return t.m===m||Boolean(t.l&&(contains(t.l,m)||contains(t.r,m)))}
 function bestPair(d,vary){let stable=15^vary,common=bestTree(stable,d).c,best=null;for(let x of trees(15))for(let y of trees(15)){let c=plus(tc(x,d),tc(y,d));if(contains(x,stable)&&contains(y,stable))c=minus(c,common);if(!best||total(c)<total(best.c))best={x,y,c,stable}}return best}
 const mc=(r,k,s)=>mmplan(r,k,s).c,pairN=r=>r*(r-1)/2;
 function crossPlan(d,order){
  const [A,B,C,D]=order,n=d[eid(A,C)],l=d[eid(B,D)],a=d[eid(A,B)],b=d[eid(B,C)],c=d[eid(C,D)],e=d[eid(D,A)],r=Math.min(n,l),q=pairN(r);
  const m1=mc(b,c,e),m2=mc(a,b,e),m3=mc(a,b,c),m4=mc(a,c,e),left=plus(m3,m4),right=plus(m1,m2),res=total(left)<=total(right)?left:right;
  let cost=plus(plus(times(m1,r+q),times(m2,q+r)),plus(times(m3,r),times(m4,r)));
  cost.add+=q*(b*c+c*e+4*b*e+a*b)+r*b*e+Math.max(r-2,0)*r*a*e+(r>1?r*a*e:0)+(r-1)*a*c+r*a*e;
  cost=plus(cost,times(res,n*l-r*r));cost.add+=(r*(l-r)+(n-r)*(l-1))*a*e;
  return {order,n,l,a,b,c,e,r,left:total(left)<=total(right),cost,diagonal_cache_words:2*r*b*e,response_words:n*a*e};
 }
 function perms(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(r=>[v,...r]))}
 function bestResponse(center,d,allow){let t=bestTree(15^(1<<center),d),best={route:"direct",t:t.t,c:t.c,center};if(allow)for(let tail of perms([0,1,2,3].filter(v=>v!==center))){const x=crossPlan(d,[center,...tail]);if(total(x.cost)<total(best.c))best={route:"cross",x,c:x.cost,center}}return best}
 function crossResponse(plan,f,d,c0){
  const {order:[A,B,C,D],n,l,a,b,c,e,r,left}=plan;
  const rows=(v,axis,p,q)=>{let x=perm(f[v],axis,d);return Array.from({length:p},(_,i)=>x.slice(i*q,(i+1)*q))};
  const Bv=rows(B,[eid(B,D),eid(A,B),eid(B,C)],l,a*b),Cv=rows(C,[eid(A,C),eid(B,C),eid(C,D)],n,b*c),Dv=rows(D,[eid(B,D),eid(C,D),eid(D,A)],l,c*e);
  const M=(x,y,u,v,w)=>mm(x,y,u,v,w,c0),V=Array.from({length:r},(_,i)=>M(Cv[i],Dv[i],b,c,e)),Q=V.map(x=>va(x,x,c0)),H=new Array(n).fill(null);
  const acc=(i,x)=>{H[i]=H[i]===null?x:va(H[i],x,c0)};
  for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
   const vij=va(va(M(va(Cv[i],Cv[j],c0),va(Dv[i],Dv[j],c0),b,c,e),V[i],c0,true),V[j],c0,true);
   Q[i]=va(Q[i],vij,c0,true);Q[j]=va(Q[j],vij,c0,true);
   const p=M(va(Bv[i],Bv[j],c0),vij,a,b,e);acc(i,p);acc(j,p)
  }
  let W=null;for(let j=0;j<r;j++){let x=M(Bv[j],Cv[j],a,b,c);W=W?va(W,x,c0):x}
  for(let i=0;i<r;i++){acc(i,M(Bv[i],Q[i],a,b,e));H[i]=va(H[i],M(W,Dv[i],a,c,e),c0,true)}
  for(let i=0;i<n;i++)for(let j=0;j<l;j++)if(i>=r||j>=r){const x=left?M(M(Bv[j],Cv[i],a,b,c),Dv[j],a,c,e):M(Bv[j],M(Cv[i],Dv[j],b,c,e),a,b,e);acc(i,x)}
  return {a:[eid(A,C),eid(A,B),eid(A,D)],x:H.flat()}
 }
 function response(p,f,d,c){let x=p.route==="direct"?runTree(p.t,f,d,c):crossResponse(p.x,f,d,c);return {a:f[p.center].a,x:perm(x,f[p.center].a,d)}}
 let responseChecks=0;if(!library)for(let d of [[2,2,2,2,2,2],[4,2,4,2,4,2],[1,4,2,4,2,1],[4,4,4,4,4,4],[8,4,8,4,8,4]]){let f=fixture(d);if(extension)f=f.map((t,i)=>({a:t.a,x:t.x.map((v,j)=>i===0||j%3===0?[v,rnd(),rnd(),rnd()]:v)}));for(let a=0;a<4;a++){let b=bestResponse(a,d,false),want=response(b,f,d,ct());for(let tail of perms([0,1,2,3].filter(v=>v!==a))){let x=crossPlan(d,[a,...tail]),c=ct(),r=response({route:"cross",x,center:a},f,d,c);must(sameVec(r.x,want.x)&&JSON.stringify(c)===JSON.stringify(x.cost),"cross response/ledger");responseChecks++}}}
 function split(t,e,d,c){const j=t.a.indexOf(e);must(j>=0&&d[e]>=2,"split");const s=size(t.a.slice(j+1),d),n=t.x.length/2,lo=new Array(n),delta=new Array(n);for(let i=0;i<n;i++){let k=Math.floor(i/s)*2*s+i%s;lo[i]=t.x[k];delta[i]=su(t.x[k+s],lo[i],c)}return {lo:{a:t.a,x:lo},delta:{a:t.a,x:delta}}}
 function bind(s,r,c){return {a:s.lo.a,x:s.lo.x.map((x,i)=>ad(x,mu(r,s.delta.x[i],c),c))}}
 function message(g0,g2coeff,claim,r,c){const g1=su(claim,g0,c),g2=ad(su(ad(g1,g1,c),g0,c),ad(g2coeff,g2coeff,c),c),b=su(su(g1,g0,c),g2coeff,c),next=ad(g0,mu(r,ad(b,mu(r,g2coeff,c),c),c),c);return {g0,g1,g2,next}}
 const messageCost={mul:2,add:9};
 function chronology(d,order){let z=[...d],r=[];if(order==="star"){for(let e=0;e<6;e++)while(z[e]>1){r.push(e);z[e]/=2}}else{while(z.some(x=>x>1))for(let e of [0,5,1,4,2,3])if(z[e]>1){r.push(e);z[e]/=2}}let ds=[[...d]];for(let e of r){let x=[...ds.at(-1)];x[e]/=2;ds.push(x)}return {r,ds}}
 function planAll(d,order,mode,includeClaim=true){const {r,ds}=chronology(d,order),N=r.length,best=new Array(N+1);best[N]={cost:ct(),steps:[]};
  const initial=bestTree(15,d);
  for(let i=N-1;i>=0;i--){
   const e=r[i],[a,b]=edges[e],d1=ds[i+1],na=size(axes(1<<a),d1),nb=size(axes(1<<b),d1),pair=bestPair(d1,(1<<a)|(1<<b));
   let c=plus(pair.c,plus({mul:na+nb,add:2*(na+nb)},messageCost));if(i===0&&includeClaim)c=plus(c,initial.c);
   let step={kind:"round",start:i,end:i+1,pair,c},bestNow={cost:plus(c,best[i+1].cost),steps:[step,...best[i+1].steps]};
   if(mode!=="round")for(let center of [a,b]){
    const p=bestResponse(center,ds[i],mode==="cross"),payload=size(axes(1<<center),ds[i]);let base=p.c;
    if(i===0&&includeClaim)base=plus(base,dc(payload));
    let running=base;
    for(let j=i;j<N&&edges[r[j]].includes(center);j++){
     let neighbor=edges[r[j]].find(v=>v!==center),u=size(axes(1<<center),ds[j+1]),v=size(axes(1<<neighbor),ds[j+1]);
     running=plus(running,plus({mul:4*u+v,add:6*u+2*v-2},messageCost));
     let c=minus(running,{mul:u,add:u}),option=plus(c,best[j+1].cost);
     if(total(option)<total(bestNow.cost))bestNow={cost:option,steps:[{kind:"star",start:i,end:j+1,p,c},...best[j+1].steps]}
    }
   }
   best[i]=bestNow
  }
  return {...best[0],r,ds,initial,includeClaim}
 }
 function run(plan,f,challenges,knownClaim){let c=ct(),claim=knownClaim,messages=[],initialClaim=knownClaim;low=ct();f=f.map(x=>({a:[...x.a],x:[...x.x]}));
  for(let step of plan.steps){let H=null;if(step.kind==="star")H=response(step.p,f,plan.ds[step.start],c);
   if(step.start===0&&plan.includeClaim){claim=step.kind==="star"?dot(f[step.p.center].x,H.x,c):runTree(plan.initial.t,f,plan.ds[0],c).x[0];initialClaim=claim}
   for(let i=step.start;i<step.end;i++){
    const e=plan.r[i],d=plan.ds[i],[a,b]=edges[e],r=challenges[i],sa=split(f[a],e,d,c),sb=split(f[b],e,d,c);let g0,gq;
    if(step.kind==="round"){
     const f0=[...f],fq=[...f],memo=new Map();f0[a]=sa.lo;f0[b]=sb.lo;fq[a]=sa.delta;fq[b]=sb.delta;
     g0=runTree(step.pair.x,f0,plan.ds[i+1],c,step.pair.stable,memo).x[0];gq=runTree(step.pair.y,fq,plan.ds[i+1],c,step.pair.stable,memo).x[0]
    }else{
     const sh=split(H,e,d,c),s=step.p.center===a?sa:sb;
     g0=dot(s.lo.x,sh.lo.x,c);gq=dot(s.delta.x,sh.delta.x,c);if(i+1<step.end)H=bind(sh,r,c)
    }
    const msg=message(g0,gq,claim,r,c);messages.push(msg);claim=msg.next;f[a]=bind(sa,r,c);f[b]=bind(sb,r,c)
   }
  }
  let final=f.reduce((x,t)=>rm(x,t.x[0]),1);must(same(final,claim),"final sumcheck relation");must(JSON.stringify(c)===JSON.stringify(plan.cost),"whole ledger "+JSON.stringify({actual:c,model:plan.cost}));return {c,low:{...low},messages,initialClaim,final}
 }
 function brute(f,d){let z=0;for(let t=0;t<prod(d);t++){let k=t,idx=[];for(let i=5;i>=0;i--){idx[i]=k%d[i];k=Math.floor(k/d[i])}let term=1;for(let v=0;v<4;v++){let q=f[v].a.reduce((s,e)=>s*d[e]+idx[e],0);term=rm(term,f[v].x[q])}z=ra(z,term)}return z}
 function bruteBind(t,e,d,r){let dd=[...d];dd[e]/=2;const n=size(t.a,dd),j=t.a.indexOf(e);if(j<0)return t;return {a:t.a,x:Array.from({length:n},(_,i)=>{let s=size(t.a.slice(j+1),d),k=Math.floor(i/s)*2*s+i%s;return ra(rm(t.x[k],rs(1,r)),rm(t.x[k+s],r))})}}
 function checkSmall(f,d,order,challenges,result){const {r,ds}=chronology(d,order);let g=brute(f,d);must(same(g,result.initialClaim),"claim oracle");for(let i=0;i<r.length;i++){let values=[0,1,2,challenges[i]].map(t=>brute(f.map(x=>bruteBind(x,r[i],ds[i],t)),ds[i+1]));let m=result.messages[i];must(sameVec(values,[m.g0,m.g1,m.g2,m.next]),"round oracle");f=f.map(x=>bruteBind(x,r[i],ds[i],challenges[i]))}}
 if(library)return {P,edges,eid,must,prod,size,total,ct,scalar,embed,same,sameVec,ad,su,mu,va,dot,ra,rs,rm,rnd,rndExt,fixture,perm,axes,trees,dimsOf,runTree,contains,crossPlan,crossResponse,response,perms,split,bind,chronology,typedMMplan,mm,resetLow:()=>{low=ct()},readLow:()=>({...low})};
 const profiles=[{d:[2,2,2,2,2,2],order:"star"},{d:[2,2,2,2,2,2],order:"interleaved"},{d:[4,4,4,4,4,4],order:"star"},{d:[4,4,4,4,4,4],order:"interleaved"},{d:[8,8,8,8,8,8],order:"star"},{d:[8,8,8,8,8,8],order:"interleaved"},{d:[16,16,16,16,16,16],order:"star"},{d:[8,16,8,8,16,8],order:"star"},{d:[16,8,16,16,8,16],order:"star"}];
 const rows=[];let oracleRounds=0,completeRuns=0;
 for(let {d,order} of profiles){const r=chronology(d,order).r,f=fixture(d),ch=r.map((_,i)=>{if(i%5===0)return extension?[0,0,0,0]:0;if(i%5===1)return extension?[1,0,0,0]:1;if(i%5===2)return extension?[P-1,0,0,0]:P-1;return extension?rndExt():rnd()});const plans=["round","direct","cross"].map(mode=>({mode,p:planAll(d,order,mode)}));let want=null;const results=[];for(let {mode,p} of plans){const x=run(p,f,ch,null);completeRuns++;if(want===null)want=x;else must(same(x.initialClaim,want.initialClaim)&&same(x.final,want.final)&&x.messages.every((m,i)=>sameVec(Object.values(m),Object.values(want.messages[i]))),"complete schedule mismatch");results.push({mode,c:x.c,logical:total(x.c),base_primitives:x.low,base_logical:total(x.low),steps:p.steps.map(s=>({kind:s.kind,start:s.start,end:s.end,center:s.p?.center,route:s.p?.route,order:s.p?.x?.order,diagonal_cache_words:s.p?.x?.diagonal_cache_words,response_words:s.p?.x?.response_words,c:s.c}))})}
  if(prod(d)<=4096){checkSmall(f,d,order,ch,want);oracleRounds+=r.length}
  let noClaim=plans.map(({mode})=>({mode,c:planAll(d,order,mode,false).cost}));
  rows.push({d,order,rounds:r.length,results,known_claim_cost:noClaim})
 }
 return {schema:"persistent-star-sumcheck-v1",field:P,challenge_field:extension?"Fp4":"Fp",checks:{field:fieldCases,extension:extensionCases,matrix:matrixChecks,response:responseChecks,completeRuns,oracleRounds},rows}
}
if(process.argv[1] && import.meta.url===pathToFileURL(process.argv[1]).href){
 const base=study(false),mixed_extension=study(true);
 console.log(JSON.stringify({schema:'persistent-star-sumcheck-study-v1',base,mixed_extension}, null, 2));
}
