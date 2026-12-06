/* Exact two-axis factorization of public ExtAlu preprocessed columns.
 * Independent synthetic arithmetic consumer; see program-basis-suffix.c.
 * Generate the two include headers by renaming the earlier standalone mains. */
#include "program-basis-public-base.h"

#define G 20
#define PC 40
#define EXP (G+PC)
#define NM 8
static const char *modes[NM]={"MaterialLead","TreeLead","Columns","TwoAxis","Deferred","Joint","JointDeferred","JointControl"};

/* Incremental exact row-space elimination. Each pivot row has unit pivot
 * and zero at every other pivot. Sorting pivots at the end preserves the
 * systematic map and prioritizes gate forms over original coordinates. */
typedef struct { int dim,n,p[EXP]; F a[EXP][EXP]; } RowSpace;
static void rs_add(RowSpace *r,const F *v){
 F x[EXP];memcpy(x,v,r->dim*sizeof(F));
 for(int i=0;i<r->n;i++)if(x[r->p[i]]){F f=fsub(0,x[r->p[i]]);for(int j=r->p[i];j<r->dim;j++)if(r->a[i][j])x[j]=axpy(x[j],f,r->a[i][j]);}
 int k=0;while(k<r->dim&&!x[k])k++;if(k==r->dim)return;
 if(x[k]!=1){F z=inv(x[k]);for(int j=k;j<r->dim;j++)if(x[j])x[j]=fm(x[j],z);}
 for(int i=0;i<r->n;i++)if(r->a[i][k]){F f=fsub(0,r->a[i][k]);for(int j=k;j<r->dim;j++)if(x[j])r->a[i][j]=axpy(r->a[i][j],f,x[j]);}
 assert(r->n<r->dim);r->p[r->n]=k;memcpy(r->a[r->n++],x,r->dim*sizeof(F));
}
static void rs_sort(RowSpace*r){for(int i=0;i<r->n;i++)for(int j=i+1;j<r->n;j++)if(r->p[j]<r->p[i]){int k=r->p[i];r->p[i]=r->p[j];r->p[j]=k;F a[EXP];memcpy(a,r->a[i],sizeof(a));memcpy(r->a[i],r->a[j],sizeof(a));memcpy(r->a[j],a,sizeof(a));}}
static F expanded_value(const F *p,int c){if(c>=G)return p[c-G];const F *s=p+10*(c/5);switch(c%5){case 0:return fadd(fadd(s[0],s[1]),fadd(s[2],s[3]));case 1:return s[0];case 2:return s[1];case 3:return s[2];default:return fadd(s[4],s[5]);}}
static void expand(const F*p,F*v){for(int i=0;i<EXP;i++)v[i]=expanded_value(p,i);}
typedef struct { uint8_t n,p[16]; F map[16][16]; size_t off; } LowBasis;
typedef struct {
 const BlockPlan *owner; size_t nb,h,bytes,stride; int rank,ng;
 uint8_t p[PC],nn[EXP],ix[EXP][PC]; F map[EXP][PC];
 LowBasis low[PC]; F *samples;
} PublicPlan;
static void make_public(const HPlan*h,PublicPlan*p){
 memset(p,0,sizeof(*p));p->owner=h->pp.blocks;p->nb=h->pp.nb;p->h=h->pp.h;
 RowSpace r={.dim=EXP};
 for(size_t x=0;x<p->nb&&r.n<PC;x++)for(int b=0;b<16&&r.n<PC;b++){F v[EXP];expand(p->owner[x].prep[b],v);rs_add(&r,v);}
 rs_sort(&r);p->rank=r.n;assert(r.n<=PC);
 for(int k=0;k<r.n;k++){p->p[k]=r.p[k];p->ng+=r.p[k]<G;for(int c=0;c<EXP;c++)if(r.a[k][c]){p->map[c][k]=r.a[k][c];p->ix[c][p->nn[c]++]=k;}}
 for(int c=0;c<G;c++)for(int j=0;j<p->nn[c];j++)assert(p->ix[c][j]<p->ng);
 /* Verify the full public input, not just sampled rows or the pivots. */
 for(size_t x=0;x<p->nb;x++)for(int b=0;b<16;b++){F v[EXP];expand(p->owner[x].prep[b],v);for(int c=0;c<EXP;c++){F z=0;for(int j=0;j<p->nn[c];j++){int k=p->ix[c][j];z=axpy(z,p->map[c][k],v[p->p[k]]);}assert(z==v[c]);}}
 /* A second exact rank factorization for the low (16-node) axis of each
  * selected public column: H[x,k] = P[x,b_k], P[x,b] = sum H[x,k]D[b,k]. */
 for(int c=0;c<p->rank;c++){
  RowSpace l={.dim=16};for(size_t x=0;x<p->nb&&l.n<16;x++){F v[16];for(int b=0;b<16;b++)v[b]=expanded_value(p->owner[x].prep[b],p->p[c]);rs_add(&l,v);}rs_sort(&l);
  LowBasis*q=p->low+c;q->n=l.n;q->off=p->stride;p->stride+=q->n;
  for(int k=0;k<l.n;k++){q->p[k]=l.p[k];for(int b=0;b<16;b++)q->map[b][k]=l.a[k][b];}
 }
 assert(p->stride<=PC*16);p->samples=calloc(p->nb*(p->stride?p->stride:1),sizeof(F));assert(p->samples);
 for(size_t x=0;x<p->nb;x++)for(int c=0;c<p->rank;c++){
  const LowBasis*q=p->low+c;F *a=p->samples+x*p->stride+q->off;for(int k=0;k<q->n;k++)a[k]=expanded_value(p->owner[x].prep[q->p[k]],p->p[c]);
  for(int b=0;b<16;b++){F z=0;for(int k=0;k<q->n;k++)if(q->map[b][k])z=axpy(z,q->map[b][k],a[k]);assert(z==expanded_value(p->owner[x].prep[b],p->p[c]));}
 }
 p->bytes=sizeof(*p)+p->nb*(p->stride?p->stride:1)*sizeof(F);
}
static void drop_public(PublicPlan*p){free(p->samples);}
static int public_guard(const Fixture*f,const HPlan*h,const PublicPlan*p){if(p->owner!=h->pp.blocks||p->nb!=f->nb||p->h!=f->h||h->pp.h!=f->h||h->pp.nb!=f->nb)return 0;for(size_t x=0;x<f->nb;x++){size_t n=f->h-16*x;if(n>16)n=16;if(!check_block(f->raw+x*16*W,n,h->pp.blocks+x))return 0;}return 1;}
static E pub_form(const PublicPlan*p,const E*v,int c){E z=zero;int started=0;for(int j=0;j<p->nn[c];j++){int k=p->ix[c][j];F a=p->map[c][k];if(!started){z=a==1?v[k]:a==P-1?sub(zero,v[k]):scale(v[k],a);started=1;}else z=eaxpy(z,a,v[k]);}return z;}
static void pub_dual(const PublicPlan*p,const E*beta,E*v){memset(v,0,PC*sizeof(E));for(int c=0;c<PC;c++){E w=beta[(c/10)*25+15+c%10];for(int j=0;j<p->nn[G+c];j++){int k=p->ix[G+c][j];v[k]=eaxpy(v[k],p->map[G+c][k],w);}}}
static void low_eval(const PublicPlan*p,const E*l,E*out){for(int c=0;c<p->rank;c++){const LowBasis*q=p->low+c;for(int k=0;k<q->n;k++){F a[16];for(int b=0;b<16;b++)a[b]=q->map[b][k];out[q->off+k]=dot(a,NULL,l,16);}}}
static void public_leaf(const PublicPlan*p,size_t x,const E*l,const E*lv,E*v,int low){for(int c=0;c<p->rank;c++){const LowBasis*q=p->low+c;if(low)v[c]=dot(p->samples+x*p->stride+q->off,NULL,lv+q->off,q->n);else{F a[16];for(int b=0;b<16;b++)a[b]=expanded_value(p->owner[x].prep[b],p->p[c]);v[c]=dot(a,NULL,l,16);}}}
/* Exact high-axis contraction of the selected base-field samples with an E
 * weight per block. Four canonical products fit in u64. Every live tile
 * is reduced and all setup/clearing/final products are included. */
static void high_eval(const PublicPlan*p,const E*w,size_t begin,E*out){
 size_t n=p->stride-begin;if(!n)return;memset(out+begin,0,n*sizeof(E));uint64_t(*a)[5]=calloc(n,sizeof(*a));assert(a);
 for(size_t x=0;x<p->nb;x++){const F*s=p->samples+x*p->stride+begin;for(size_t k=0;k<n;k++)for(int j=0;j<5;j++){a[k][j]+=(uint64_t)s[k]*w[x].x[j];INC(wide,1);}if(x%4==3||x+1==p->nb){for(size_t k=0;k<n;k++)for(int j=0;j<5;j++){out[begin+k].x[j]=fadd(out[begin+k].x[j],wide_reduce(a[k][j]));a[k][j]=0;}}}free(a);
}
static void public_b_joint(const Fixture*f,const PublicPlan*p,const E*wb,E*b){E hi[PC*16];high_eval(p,f->eq,0,hi);for(int c=0;c<p->rank;c++){const LowBasis*q=p->low+c;for(int k=0;k<q->n;k++){E v=mul(wb[c],hi[q->off+k]);for(int j=0;j<16;j++)if(q->map[j][k])b[j]=eaxpy(b[j],q->map[j][k],v);}}}
/* Same exact main basis and prior residual/quotient arithmetic. Only the
 * public GKR linear form changes contraction order. */
static void main_weights(const BlockPlan*p,const E*beta,E*w,int*cols,int*n){*n=0;for(int b=0;b<p->nfree;b++)for(int j=0;j<5;j++){E v=zero;int started=0;for(int ii=0;ii<p->cn[b];ii++){int u=p->cv[b][ii];F k=p->map[u][b];E x=beta[mcol(u,j)];if(!started){v=k==1?x:k==P-1?sub(zero,x):scale(x,k);started=1;}else v=eaxpy(v,k,x);}w[*n]=v;cols[(*n)++]=mcol(p->free_col[b],j);}}
static int public_skip(const Fixture*f,const HPlan*h,const PublicPlan*p,int joint,Result*res){
 if(!public_guard(f,h,p))return 0;memset(res,0,sizeof(*res));res->nb=f->nb;E w[N],beta[W],wb[PC],a[2][32]={0},b[16]={0};weights(f->alpha,w,N);weights(f->beta,beta,W);pub_dual(p,beta,wb);
 for(size_t x=0;x<f->nb;x++){size_t real=f->h-16*x;if(real>16)real=16;const F*raw=f->raw+16*x*W;const BlockPlan*q=h->pp.blocks+x;F rr[2][32][N];uint8_t ac[2][32][N];planned_residual(raw,real,q,rr,ac);
  E wt[W];int cols[W],n;main_weights(q,beta,wt,cols,&n);if(!joint)for(int c=0;c<p->rank;c++)wt[n+c]=wb[c];
  for(size_t j=0;j<real;j++){F v[W];for(int i=0;i<n;i++)v[i]=raw[j*W+cols[i]];if(!joint)for(int c=0;c<p->rank;c++)v[n+c]=expanded_value(q->prep[j],p->p[c]);b[j]=add(b[j],mul(dot(v,NULL,wt,n+(joint?0:p->rank)),f->eq[x]));}
  for(int g=0;g<2;g++)for(int j=0;j<16*(g+1);j++){int any=0;for(int k=0;k<N;k++)any|=ac[g][j][k];if(any)a[g][j]=add(a[g][j],mul(dot(rr[g][j],ac[g][j],w,N),f->eq[x]));}
 }
 if(joint)public_b_joint(f,p,wb,b);
 E inner[46]={0},elo[16],bc[16];quotient(a,inner);ecoef(b,bc,-1);ecoef(f->low,elo,-1);for(int i=0;i<16;i++)inner[i]=add(inner[i],bc[i]);for(int i=0;i<16;i++)for(int j=0;j<46;j++)res->coeff[i+j]=add(res->coeff[i+j],mul(elo[i],inner[j]));for(int i=0;i<61;i+=16)res->claim=add(res->claim,res->coeff[i]);res->claim=scale(res->claim,16);return 1;
}
static State pub_state(const Level*l,int r){size_t m=l->basis*5,p=l->n*(r+1);State s={calloc(m?m:1,sizeof(E)),calloc(p,sizeof(E)),(m+p)*sizeof(E)};assert(s.main&&s.prep);return s;}
/* Defer only passive independent public coordinates. All round messages
 * retain the original B, required gate forms, and main low-dimensional state.
 * No final challenge is read before its own message is emitted. */
static void projected(const Fixture*f,const Challenges*c,const HPlan*h,const PublicPlan*p,int mode,SResult*out){
 int low=mode>=3,def=mode==4||mode==6,joint=mode>=5,keep=def?p->ng:p->rank,pp=keep+1;assert(c->d==h->depth);memset(out,0,sizeof(*out));double start=now();Result q;assert(public_skip(f,h,p,joint,&q));memcpy(out->skip,q.coeff,sizeof(q.coeff));out->claim=q.claim;out->skip_sec=now()-start;start=now();
 E w[N],ww[N],beta[W],wb[PC],l[16],elo[16],lv[PC*16];weights(f->alpha,w,N);weights(f->beta,beta,W);dual(w,ww);pub_dual(p,beta,wb);lage(f->r0,l);ecoef(f->low,elo,-1);if(low)low_eval(p,l,lv);E pref=horner(elo,16,f->r0),norm=zero;State st=pub_state(h->level,keep);out->peak=st.bytes;out->leaf_basis=h->level[0].basis;out->root_basis=h->level[h->depth].basis;
 for(size_t x=0;x<f->nb;x++){size_t real=f->h-16*x;if(real>16)real=16;const F*raw=f->raw+16*x*W;const BlockPlan*bp=h->pp.blocks+x;const HNode*n=h->level[0].node+x;E basis[NV*5]={0},pr[PC],B=zero;leaf_basis(raw,real,bp,l,basis);
  for(int k=0;k<n->n;k++)for(int j=0;j<5;j++){E weight=zero;int init=0;for(int v=0;v<NV;v++)if(n->map[v][k]){F a=n->map[v][k];E w0=beta[mcol(v,j)];if(!init){weight=a==1?w0:a==P-1?sub(zero,w0):scale(w0,a);init=1;}else weight=eaxpy(weight,a,w0);}B=add(B,mul(weight,basis[5*k+j]));}
  public_leaf(p,x,l,lv,pr,low);for(int k=0;k<p->rank;k++)B=add(B,mul(wb[k],pr[k]));for(int k=0;k<n->n;k++)smap(basis+5*k,basis+5*k,0);memcpy(mainptr(&st,h->level,x,1),basis,5*n->n*sizeof(E));memcpy(st.prep+x*pp,pr,keep*sizeof(E));st.prep[x*pp+keep]=B;
 }
 for(int round=0;round<c->d;round++){
  const Level*cl=&h->level[round],*pl=&h->level[round+1];State next=pub_state(pl,keep);if(st.bytes+next.bytes>out->peak)out->peak=st.bytes+next.bytes;size_t en=(size_t)1<<(c->d-round-1);E*eq=malloc(en*sizeof(E));assert(eq);eqtable(eq,c->z+round+1,c->d-round-1);E vals[4]={0},top=zero,coef[4],z=c->z[round];int missing=(round&&pl->n>8)?(nz(z)?1:0):-1;
  for(size_t i=0;i<pl->n;i++){size_t li=2*i,ri=li+1;const HNode*pa=pl->node+i,*ln=cl->node+li,*rn=ri<cl->n?cl->node+ri:&empty_node;const E*lt=mainptr(&st,cl,li,1),*rt=ri<cl->n?mainptr(&st,cl,ri,1):NULL,*lp=st.prep+li*pp,*rp=ri<cl->n?st.prep+ri*pp:NULL;E lower[NV*5],hi[NV*5],delta[NV*5],glo[G],gd[G],b0=lp[keep],bd=sub(rp?rp[keep]:zero,b0);
   for(int k=0;k<pa->n;k++){int v=pa->free[k];readvec(ln,lt,v,1,lower+5*k);if(rt)readvec(rn,rt,v,1,hi+5*k);else memset(hi+5*k,0,5*sizeof(E));for(int j=0;j<5;j++)delta[5*k+j]=sub(hi[5*k+j],lower[5*k+j]);}
   for(int k=0;k<G;k++){glo[k]=pub_form(p,lp,k);gd[k]=sub(rp?pub_form(p,rp,k):zero,glo[k]);}
   int any=0;for(int s=0;s<4;s++)for(int k=3;k<=4;k++)if((pa->mask[s]&(1u<<k))&&nz(gd[5*s+k]))any=1;if(any)top=add(top,mul(eq[i],leading(pa,delta,gd,ww,1)));
   for(int t=0;t<3;t++)if(t!=missing){E b[NV*5],raw[NV*5]={0},g[G];for(int k=0;k<pa->n*5;k++)b[k]=evalval(lower[k],delta[k],t);for(int v=0;v<NV;v++)if(pa->need[v])readvec(pa,b,v,1,raw+5*v);for(int k=0;k<G;k++)g[k]=evalval(glo[k],gd[k],t);E v=add(grouped(pa,raw,g,ww,1),evalval(b0,bd,t));vals[t]=add(vals[t],mul(eq[i],v));}
  }free(eq);if(missing==0)vals[0]=norm;else if(missing==1)vals[1]=mul(sub(norm,mul(sub(one,z),vals[0])),einv(z));E sum=add(mul(sub(one,z),vals[0]),mul(z,vals[1]));if(round)assert(eqe(sum,norm));else assert(eqe(mul(pref,sum),horner(out->skip,61,f->r0)));poly_lead(vals,top,coef);E a=mul(pref,sub(one,z)),b=mul(pref,sub(add(z,z),one));for(int k=0;k<4;k++){out->msg[round][k]=add(out->msg[round][k],mul(a,coef[k]));out->msg[round][k+1]=add(out->msg[round][k+1],mul(b,coef[k]));}
  /* In an actual prover r is sampled only here, after the message. */
  E r=c->r[round];norm=horner(coef,4,r);pref=mul(pref,eqfactor(z,r));
  for(size_t i=0;i<pl->n;i++){size_t li=2*i,ri=li+1;const HNode*pa=pl->node+i,*ln=cl->node+li,*rn=ri<cl->n?cl->node+ri:&empty_node;const E*lt=mainptr(&st,cl,li,1),*rt=ri<cl->n?mainptr(&st,cl,ri,1):NULL,*lp=st.prep+li*pp,*rp=ri<cl->n?st.prep+ri*pp:NULL;E*outmain=mainptr(&next,pl,i,1);E lo[5],hi[5];for(int k=0;k<pa->n;k++){int v=pa->free[k];readvec(ln,lt,v,1,lo);if(rt)readvec(rn,rt,v,1,hi);else memset(hi,0,sizeof(hi));for(int j=0;j<5;j++)outmain[k*5+j]=foldval(lo[j],hi[j],r);}for(int k=0;k<pp;k++)next.prep[i*pp+k]=foldval(lp[k],rp?rp[k]:zero,r);}
  drop_state(&st);st=next;
 }
 E final[NV*5],pv[PC];const Level*rootl=&h->level[h->depth];for(int v=0;v<NV;v++){readvec(rootl->node,st.main,v,1,final+5*v);smap(final+5*v,final+5*v,1);for(int j=0;j<5;j++)out->opening[mcol(v,j)]=final[5*v+j];}memcpy(pv,st.prep,keep*sizeof(E));
 if(def&&p->ng<p->rank){size_t en=(size_t)1<<c->d;E*eq=malloc(en*sizeof(E));assert(eq);eqtable(eq,c->r,c->d);E hi[PC*16];high_eval(p,eq,p->low[p->ng].off,hi);free(eq);for(int k=p->ng;k<p->rank;k++){const LowBasis*lb=p->low+k;pv[k]=edot(hi+lb->off,lv+lb->off,lb->n);}}
 for(int k=0;k<PC;k++)out->opening[(k/10)*25+15+k%10]=pub_form(p,pv,G+k);E val=raw_eval(out->opening,f->alpha,beta);out->closing=mul(pref,val);if(c->d)assert(eqe(val,norm));else assert(eqe(out->closing,horner(out->skip,61,f->r0)));drop_state(&st);out->suffix_sec=now()-start;
}
static void run_mode(const Fixture*f,const Challenges*c,const HPlan*h,const PublicPlan*p,int m,SResult*r){if(m<2)suffix(f,c,h,m==0?7:8,r,1);else projected(f,c,h,p,m,r);}
/* Additional dense public control: random opcodes, multiplicities and a
 * permutation of distinct public addresses. Valid explicit assertions;
 * like all prior fixtures, no cross-chip lookup proof is claimed. */
static Fixture public_fixture(size_t real,int shape,uint64_t seed,int pad){if(shape<7)return sfixture(real,shape,seed,pad);Fixture f=sfixture(real,2,seed,pad);rng=seed^UINT64_C(0x8793432fed);size_t n=12*real;F*per=malloc(n*sizeof(F));assert(per);for(size_t i=0;i<n;i++)per[i]=i;for(size_t i=n-1;i>0;i--){size_t j=randomf()%(i+1);F a=per[i];per[i]=per[j];per[j]=a;}for(size_t r=0;r<real;r++)for(int s=0;s<4;s++){F*t=f.raw+r*W+25*s;E b=randome(),q=randome(),a=mul(b,q),o;int op=randomf()%4;memset(t+15,0,6*sizeof(F));t[15+op]=1;t[24]=randomf();if(op==3){t[19]=t[24]!=0;t[20]=randomf()%2;}o=op==0?add(a,b):op==1?sub(a,b):op==2?mul(a,b):q;memcpy(t,o.x,20);memcpy(t+5,a.x,20);memcpy(t+10,b.x,20);for(int j=0;j<3;j++)t[21+j]=per[12*r+3*s+j];}free(per);return f;}
static void validate_public(void){split_check();size_t hs[]={1,16,17,33,65,113};int cases=0,checks=0,late=0,neg=0,rounds=0;for(int s=0;s<8;s++)for(int i=0;i<6;i++){Fixture f=public_fixture(hs[i],s,451+13*s+i,i%2);Challenges c=challenges(&f,909+s*6+i,i);if(i==0)f.alpha=zero;if(i==1)f.r0=lift(root[3]);if(i==5)f.r0=zero;HPlan h=hierarchy(&f);PublicPlan p;make_public(&h,&p);SResult ref,r;run_mode(&f,&c,&h,&p,0,&ref);for(int m=1;m<NM;m++){run_mode(&f,&c,&h,&p,m,&r);sames(&ref,&r,c.d,1);checks++;}soracle(&f,&c,&ref);for(F x=0;x<64;x++)assert(eqe(horner(ref.skip,61,lift(x)),oracle(&f,x)));if(c.d){Challenges z=c;z.r[c.d-1]=add(z.r[c.d-1],one);run_mode(&f,&z,&h,&p,6,&r);assert(!memcmp(ref.skip,r.skip,sizeof(r.skip)));assert(!memcmp(ref.msg,r.msg,c.d*5*sizeof(E)));soracle(&f,&z,&r);late++;}F old=f.raw[21];f.raw[21]=fadd(old,1);Result sent={.nb=123};assert(!public_skip(&f,&h,&p,1,&sent)&&sent.nb==123);f.raw[21]=old;neg++;cases++;rounds+=c.d;drop_public(&p);drop_h(&h);release_fixture(&f);}fprintf(stderr,"validated %d fixtures, %d alternate paths, %d independent skip points, %d binary point checks, %d later challenge checks, %d stale-public rejection checks, 128 ring cases\n",cases,checks,cases*64,rounds*5,late,neg);}
int main(int argc,char**argv){plan();small_plan();split_plan();inv2=inv(2);inv3=inv(3);inv6=inv(6);validate_public();int rep=argc>1?atoi(argv[1]):3;uint64_t seed=argc>2?strtoull(argv[2],NULL,10):123;int cold=argc>3?atoi(argv[3]):0,small=argc>4?atoi(argv[4]):0,focus=argc>5?atoi(argv[5]):-1;puts("shape,real,height,rep,mode,seconds,skip_seconds,suffix_seconds,hplan_seconds,pplan_seconds,hplan_bytes,pplan_bytes,state_peak,rank,gates,low_rank_sum,mul,add,wide,red,fft,terms,skipped,linear_checks");for(int sh=0;sh<8;sh++){if(focus>=0&&sh!=focus)continue;for(int hi=0;hi<(small?1:3);hi++){size_t real=small?65:(size_t[]){1000,4093,16384}[hi];Fixture f=public_fixture(real,sh,seed+sh*11+hi,1);Challenges c=challenges(&f,seed+777+sh*11+hi,0);double t=now();HPlan h=hierarchy(&f);double ht=now()-t;t=now();PublicPlan p;make_public(&h,&p);double pt=now()-t;SResult ref,r;run_mode(&f,&c,&h,&p,0,&ref);for(int j=0;j<rep;j++)for(int k=0;k<NM;k++){int m=(k+j+seed%NM)%NM;memset(&ct,0,sizeof(ct));double a=now(),hs=ht,ps=m<2?0:pt;if(cold){double b=now();HPlan fresh=hierarchy(&f);hs=now()-b;PublicPlan q={0};if(m>=2){b=now();make_public(&fresh,&q);ps=now()-b;}run_mode(&f,&c,&fresh,&q,m,&r);if(m>=2)drop_public(&q);drop_h(&fresh);}else run_mode(&f,&c,&h,&p,m,&r);double time=now()-a;sames(&ref,&r,c.d,1);printf("%d,%zu,%zu,%d,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%zu,%zu,%zu,%d,%d,%zu,%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64"\n",sh,real,f.h,j,modes[m],time,r.skip_sec,r.suffix_sec,hs,ps,h.bytes,m<2?0:p.bytes,r.peak,p.rank,p.ng,p.stride,ct.mul,ct.add,ct.wide,ct.red,ct.fft,ct.terms,ct.skipped,ct.linear_checks);fflush(stdout);}drop_public(&p);drop_h(&h);release_fixture(&f);}}return 0;}
