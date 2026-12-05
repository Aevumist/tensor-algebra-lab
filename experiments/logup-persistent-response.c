/* Independent exact LogUp-GKR round-sequence experiment, KoalaBear quintic.
 * Public synthetic input only. No Fiat-Shamir or proof-system integration. */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <assert.h>
#define P UINT32_C(2130706433)
#define MAX_BITS 24
#define MAX_CHIPS 8
typedef uint32_t F;
typedef struct {F x[5];} E;
typedef struct {E n0,d0,n1,d1;} Cell;
typedef struct {size_t width,real; Cell *v; int cached; E factor,linear,quadratic;} Chip;
typedef struct {size_t rows,cols,nc; Chip c[MAX_CHIPS]; int mixed;} Layer;
typedef struct {uint64_t em,sm,ea,fa,cache_builds,lazy_rounds,skip_cells,materialized;} Counts;
static Counts ct;
#ifdef COUNT
#define INC(x) (++ct.x)
#define INCN(x,n) (ct.x+=(n))
#else
#define INC(x) ((void)0)
#define INCN(x,n) ((void)0)
#endif
static const E Z={{0}},O={{1}};
static inline F fa(F a,F b){F x=a+b;return x>=P?x-P:x;}
static inline F fs(F a,F b){return a>=b?a-b:a+P-b;}
static inline F fm(F a,F b){return (F)((uint64_t)a*b%P);}
static inline E add(E a,E b){INC(ea);for(int k=0;k<5;k++)a.x[k]=fa(a.x[k],b.x[k]);return a;}
static inline E sub(E a,E b){INC(ea);for(int k=0;k<5;k++)a.x[k]=fs(a.x[k],b.x[k]);return a;}
static inline E scale(E a,F b){INC(sm);for(int k=0;k<5;k++)a.x[k]=fm(a.x[k],b);return a;}
static inline E mul(E a,E b){INC(em);F z[9];
#define M(i,j) ((uint64_t)a.x[i]*b.x[j])
 z[0]=M(0,0)%P; z[1]=(M(0,1)+M(1,0))%P; z[2]=(M(0,2)+M(1,1)+M(2,0))%P;
 z[3]=(M(0,3)+M(1,2)+M(2,1)+M(3,0))%P;
 z[4]=fa((M(0,4)+M(1,3)+M(2,2)+M(3,1))%P,M(4,0)%P);
 z[5]=(M(1,4)+M(2,3)+M(3,2)+M(4,1))%P;z[6]=(M(2,4)+M(3,3)+M(4,2))%P;
 z[7]=(M(3,4)+M(4,3))%P;z[8]=M(4,4)%P;
#undef M
 for(int k=8;k>=5;k--){z[k-5]=fa(z[k-5],z[k]);z[k-3]=fs(z[k-3],z[k]);}
 E out;memcpy(out.x,z,sizeof(out.x));return out;
}
static E slow_mul(E a,E b){F z[9]={0};for(int i=0;i<5;i++)for(int j=0;j<5;j++)z[i+j]=fa(z[i+j],fm(a.x[i],b.x[j]));for(int k=8;k>=5;k--){z[k-5]=fa(z[k-5],z[k]);z[k-3]=fs(z[k-3],z[k]);}E r;memcpy(r.x,z,sizeof(r.x));return r;}
static int eq(E a,E b){return memcmp(&a,&b,sizeof(E))==0;}
static int zero(E a){return eq(a,Z);}
static E from(F x){E a=Z;a.x[0]=x;return a;}
static E powe(E a,uint32_t b){E r=O;while(b){if(b&1)r=mul(r,a);b>>=1;if(b)a=mul(a,a);}return r;}
static E inv(E a){assert(!zero(a));E r=O;for(int i=4;i>=0;i--){if(i!=4)r=powe(r,P);r=mul(r,powe(a,i?P-1:P-2));}assert(eq(mul(r,a),O));return r;}
static inline E lin(E a,E b,E t){return add(a,mul(t,sub(b,a)));}
static inline Cell fold(Cell a,Cell b,E r){return (Cell){lin(a.n0,b.n0,r),lin(a.d0,b.d0,r),lin(a.n1,b.n1,r),lin(a.d1,b.d1,r)};}
static Cell delta(Cell a,Cell b,int mixed){Cell d; if(mixed){INC(fa);INC(fa);d.n0=(E){{fs(b.n0.x[0],a.n0.x[0])}};d.n1=(E){{fs(b.n1.x[0],a.n1.x[0])}};}else{d.n0=sub(b.n0,a.n0);d.n1=sub(b.n1,a.n1);}d.d0=sub(b.d0,a.d0);d.d1=sub(b.d1,a.d1);return d;}
static Cell pad(int shear,E il){return (Cell){shear?il:Z,O,Z,O};}
static void *alloc(size_t n,size_t z){void *p=calloc(n?n:1,z);assert(p);return p;}
static unsigned ceil_lg(size_t n){unsigned k=0;size_t m=1;while(m<n){m*=2;k++;}return k;}
static unsigned lg(size_t n){assert(n&&!(n&(n-1)));unsigned k=0;while(n>1){n>>=1;k++;}return k;}
static size_t min(size_t a,size_t b){return a<b?a:b;}
static uint64_t state=1;static F rng(void){state^=state<<13;state^=state>>7;state^=state<<17;return (F)(state%P);}
static E rand_e(void){E a;for(int k=0;k<5;k++)a.x[k]=rng();return a;}
static Layer fixture(size_t rows,size_t nc,const size_t *width,const size_t *real,int mixed){Layer l={.rows=rows,.nc=nc,.mixed=mixed};size_t c=0;for(size_t k=0;k<nc;k++){Chip *s=&l.c[k];s->width=width[k];s->real=real[k];assert(real[k]<=rows);s->v=alloc(s->real*s->width,sizeof(Cell));for(size_t i=0;i<s->real*s->width;i++)s->v[i]=(Cell){mixed?from(rng()):rand_e(),rand_e(),mixed?from(rng()):rand_e(),rand_e()};c+=s->width;}l.cols=1;while(l.cols<c)l.cols*=2;return l;}
static void release(Layer *l){for(size_t k=0;k<l->nc;k++)free(l->c[k].v);l->nc=0;}
static Layer clone(const Layer *l,int shear,E il){Layer r=*l;for(size_t k=0;k<r.nc;k++){size_t n=l->c[k].real*l->c[k].width;r.c[k].v=alloc(n,sizeof(Cell));for(size_t i=0;i<n;i++){Cell a=l->c[k].v[i];if(shear)a.n0=add(a.n0,mul(il,a.d0));r.c[k].v[i]=a;}}return r;}
static E *weights(const E *p,unsigned n){E *w=alloc((size_t)1<<n,sizeof(E));w[0]=O;for(unsigned k=0;k<n;k++){size_t h=(size_t)1<<k;for(size_t i=0;i<h;i++){E x=mul(w[i],p[k]);w[i+h]=x;w[i]=sub(w[i],x);}}return w;}
static E sum(const E *w,size_t n){E s=Z;for(size_t i=0;i<n;i++)s=add(s,w[i]);return s;}
static Cell get(const Layer *l,size_t r,size_t col){size_t off=0;for(size_t k=0;k<l->nc;k++){const Chip *c=&l->c[k];if(col<off+c->width){if(r<c->real)return c->v[r*c->width+col-off];return pad(0,Z);}off+=c->width;}return pad(0,Z);}
static inline E qref(Cell a,E lambda){return add(mul(lambda,add(mul(a.n0,a.d1),mul(a.n1,a.d0))),mul(a.d0,a.d1));}
/* Strong split control defers lambda until after weighted reduction. In the
 * first round it uses base-field numerator products. Local shear applies the
 * very same rank-2 factorization at each moment rather than persisting it. */
enum {SPLIT=0,LOCAL=1,PERSIST=2,LAZY=3,LAZYSCALE=4,PERSIST_CONTROL=5};
typedef struct {E a,b;} Pair;
static inline Pair bracket(Cell x,int mode,int mixed,E il){if(mode==SPLIT){E n=mixed?add(scale(x.d1,x.n0.x[0]),scale(x.d0,x.n1.x[0])):add(mul(x.n0,x.d1),mul(x.n1,x.d0));return (Pair){n,mul(x.d0,x.d1)};}E a=x.n0;if(mode==LOCAL)a=add(a,mul(il,x.d0));return (Pair){add(mul(a,x.d1),mul(x.n1,x.d0)),Z};}
static inline Pair acc(Pair s,Pair x,E w,int mode){s.a=add(s.a,mul(x.a,w));if(mode==SPLIT)s.b=add(s.b,mul(x.b,w));return s;}
static inline Pair plus(Pair s,Pair x,int mode){s.a=add(s.a,x.a);if(mode==SPLIT)s.b=add(s.b,x.b);return s;}
static inline E finish(Pair x,int mode,E lambda){return mode==SPLIT?add(mul(lambda,x.a),x.b):mul(lambda,x.a);}
static inline Pair pad_bracket(int mode,E il){return mode==SPLIT?(Pair){Z,O}:(Pair){il,Z};}
/* Row MSB first; real-prefix shape and virtual (0,1,0,1) pads. A missing
 * pair has constant Q=1 and quadratic coefficient 0, handled as one sum. */
/* During consecutive entirely padded-high rounds the same centered table
 * is restricted only by a scalar. The local low-bit weights do not change.
 * Store its linear and quadratic response (Q/lambda) once; retain a separate
 * scale and the product of the remaining omitted zero-bit equality factors. */
static void cache_response(Chip *c,const E *wc,const E *rp,E il,int recompute){
 if(c->cached&&!recompute)return;
 INC(cache_builds);if(!c->cached)c->factor=O;
 c->cached=1;c->linear=Z;c->quadratic=Z;
 E *w=weights(rp,ceil_lg(c->real));
 for(size_t r=0;r<c->real;r++){E a=Z,b=Z;for(size_t j=0;j<c->width;j++){Cell x=c->v[r*c->width+j];x.n0=sub(x.n0,il);x.d0=sub(x.d0,O);x.d1=sub(x.d1,O);E lin=add(add(x.n0,x.n1),mul(il,x.d1));E quad=add(mul(x.n0,x.d1),mul(x.n1,x.d0));a=add(a,mul(wc[j],lin));b=add(b,mul(wc[j],quad));}c->linear=add(c->linear,mul(w[r],a));c->quadratic=add(c->quadratic,mul(w[r],b));}
 free(w);
}
static void materialize(Chip *c,E il){if(!c->cached)return;INCN(materialized,c->real*c->width);Cell p=pad(1,il);for(size_t i=0;i<c->real*c->width;i++){Cell x=c->v[i];c->v[i]=(Cell){lin(p.n0,x.n0,c->factor),lin(p.d0,x.d0,c->factor),lin(p.n1,x.n1,c->factor),lin(p.d1,x.d1,c->factor)};}c->cached=0;}
static void moments(Layer *l,const E *wr,const E *wc,int mode,int mixed,E il,int hi_anchor,E *anchor,E *quad,E lambda,int lazy,const E *rp){
 size_t half=l->rows/2,off=0;Pair A={Z,Z},B={Z,Z};Cell pv=pad(mode==PERSIST,il);Pair pb=pad_bracket(mode,il);
 for(size_t k=0;k<l->nc;k++){Chip *c=&l->c[k];size_t active=min(half,c->real);E cs=sum(wc+off,c->width),used=Z;
 if(lazy && c->real && c->real<=half && (c->cached||lg(l->rows)-ceil_lg(c->real)>=2)){INC(lazy_rounds);assert(mode==PERSIST);cache_response(c,wc+off,rp,il,lazy==2);E upper=O;for(unsigned bit=ceil_lg(c->real);bit<lg(half);bit++)upper=mul(upper,sub(O,rp[bit]));E scale1=mul(upper,c->factor),linv=mul(scale1,c->linear),quadval=mul(mul(scale1,c->factor),c->quadratic),constant=mul(il,cs);E av=hi_anchor?constant:add(add(constant,linv),quadval);A.a=add(A.a,av);B.a=add(B.a,quadval);off+=c->width;continue;}
 materialize(c,il);
 for(size_t r=0;r<active;r++){Pair ar={Z,Z},br={Z,Z};int hi_real=r+half<c->real;const Cell *lo=c->v+r*c->width,*hi=hi_real?c->v+(r+half)*c->width:NULL;
 if(hi_anchor&&!hi_real)ar=acc(ar,pb,cs,mode);
 for(size_t j=0;j<c->width;j++){Cell a=lo[j],b=hi_real?hi[j]:pv;E w=wc[off+j];if(!hi_anchor||hi_real)ar=acc(ar,bracket(hi_anchor?b:a,mode,mixed,il),w,mode);br=acc(br,bracket(delta(a,b,mixed),mode,mixed,il),w,mode);}
 A=acc(A,ar,wr[r],mode);B=acc(B,br,wr[r],mode);used=add(used,wr[r]);}
 E missing=mul(sub(O,used),cs);A=acc(A,pb,missing,mode);off+=c->width;
 }
 A=acc(A,pb,sum(wc+off,l->cols-off),mode);
 *anchor=finish(A,mode,lambda);*quad=finish(B,mode,lambda);
}
static void fold_layer(Layer *l,E r,int shear,int promote,E il){size_t h=l->rows/2;Cell pv=pad(shear,il);for(size_t k=0;k<l->nc;k++){Chip *c=&l->c[k];if(c->cached){assert(c->real<=h&&shear&&!promote);INCN(skip_cells,c->real*c->width);c->factor=mul(c->factor,sub(O,r));continue;}size_t n=min(h,c->real);for(size_t i=0;i<n;i++)for(size_t j=0;j<c->width;j++){size_t off=i*c->width+j;Cell a=c->v[off],b=i+h<c->real?c->v[off+h*c->width]:pv;Cell f;if(l->mixed){INC(fa);INC(fa);f.n0=add(a.n0,scale(r,fs(b.n0.x[0],a.n0.x[0])));f.n1=add(a.n1,scale(r,fs(b.n1.x[0],a.n1.x[0])));f.d0=lin(a.d0,b.d0,r);f.d1=lin(a.d1,b.d1,r);}else f=fold(a,b,r);if(promote)f.n0=add(f.n0,mul(il,f.d0));c->v[off]=f;}c->real=n;}l->rows=h;l->mixed=0;}
static void pack(Layer *l,int shear,E il){size_t width=0;for(size_t k=0;k<l->nc;k++)width+=l->c[k].width;Cell *v=alloc(width,sizeof(Cell));size_t off=0;for(size_t k=0;k<l->nc;k++){Chip *c=&l->c[k];materialize(c,il);for(size_t i=0;i<c->width;i++)v[off+i]=c->real?c->v[i]:pad(shear,il);off+=c->width;free(c->v);}l->nc=1;l->c[0]=(Chip){.width=1,.real=width,.v=v};l->rows=l->cols;l->cols=1;}
typedef struct {unsigned n; E msg[MAX_BITS][4];Cell final;E claim,next_n,next_d;} Result;
static E eval_poly(const E *p,E x){return add(p[0],mul(x,add(p[1],mul(x,add(p[2],mul(x,p[3]))))));}
static E eq_at(E a,E b){return add(mul(sub(O,a),sub(O,b)),mul(a,b));}
/* The input claim comes from the preceding GKR layer. No witness-dependent
 * challenge selection, no division by a potentially zero prefix. */
static Result run(const Layer *src,const E *point,const E *ch,E lambda,E initial,E line,int requested){unsigned nr=lg(src->rows),nc=lg(src->cols);assert(nr+nc<=MAX_BITS);Result out={.n=nr+nc};int mode=zero(lambda)?SPLIT:(requested>=PERSIST?PERSIST:requested);int lazy=mode==PERSIST&&(requested==LAZY||requested==LAZYSCALE)?(requested==LAZY?1:2):0;E il=mode==SPLIT?Z:inv(lambda);int shear=mode==PERSIST&&!src->mixed;Layer l=clone(src,shear,il);E norm=initial,prefix=O;E *wc=weights(point,nc);E one=O;
 for(unsigned round=0;round<out.n;round++){
 if(round==nr){pack(&l,shear,il);free(wc);wc=NULL;}
 unsigned k=out.n-1-round;const E c=point[k],r=ch[k];int active_mode=src->mixed&&round==0?SPLIT:mode;E *wr=weights(round<nr?point+nc:point,lg(l.rows)-1);E a,b;
 moments(&l,wr,wc?wc:&one,active_mode,src->mixed&&round==0,il,zero(c),&a,&b,lambda,(round<nr&&shear)?lazy:0,point+nc);free(wr);
 E h0,h1;if(zero(c)){h0=norm;h1=a;}else{h0=a;h1=mul(sub(norm,mul(sub(O,c),h0)),inv(c));}
 E hlin=sub(sub(h1,h0),b),e0=sub(O,c),e1=sub(add(c,c),O);
 E *m=out.msg[round];m[0]=mul(prefix,mul(e0,h0));m[1]=mul(prefix,add(mul(e0,hlin),mul(e1,h0)));m[2]=mul(prefix,add(mul(e0,b),mul(e1,hlin)));m[3]=mul(prefix,mul(e1,b));
 assert(eq(add(m[0],eval_poly(m,O)),mul(prefix,norm)));
 norm=add(h0,mul(r,add(hlin,mul(r,b))));prefix=mul(prefix,add(e0,mul(e1,r)));
 int promote=mode==PERSIST&&!shear;fold_layer(&l,r,shear,promote,il);if(promote)shear=1;
 }
 free(wc);if(nc==0&&l.nc!=1)pack(&l,shear,il);materialize(&l.c[0],il);out.final=l.c[0].real?l.c[0].v[0]:pad(shear,il);if(shear)out.final.n0=sub(out.final.n0,mul(il,out.final.d0));out.claim=mul(prefix,norm);assert(eq(out.claim,mul(prefix,qref(out.final,lambda))));out.next_n=lin(out.final.n0,out.final.n1,line);out.next_d=lin(out.final.d0,out.final.d1,line);release(&l);return out;}
/* Independent dense definition: construct all four MLEs, evaluate each round
 * at 0,1,2,3, and independently fold at the challenge. Only small fixtures. */
static E input_claim(const Layer *l,const E *pt,E lam){E *w=weights(pt,lg(l->rows)+lg(l->cols));E a=Z;for(size_t r=0;r<l->rows;r++)for(size_t c=0;c<l->cols;c++)a=add(a,mul(w[r*l->cols+c],qref(get(l,r,c),lam)));free(w);return a;}
static void oracle(const Layer *l,const E *pt,const E *ch,E lam,E line,const Result *o){unsigned n=lg(l->rows)+lg(l->cols);size_t len=l->rows*l->cols;Cell *v=alloc(len,sizeof(Cell));for(size_t i=0;i<len;i++)v[i]=get(l,i/l->cols,i%l->cols);E prefix=O;for(unsigned r=0;r<n;r++){unsigned k=n-r-1;size_t h=len/2;E *w=weights(pt,k);for(F t=0;t<4;t++){E s=Z,x=from(t);for(size_t i=0;i<h;i++)s=add(s,mul(w[i],qref(fold(v[i],v[i+h],x),lam)));s=mul(mul(prefix,eq_at(pt[k],x)),s);assert(eq(s,eval_poly(o->msg[r],x)));}free(w);for(size_t i=0;i<h;i++)v[i]=fold(v[i],v[i+h],ch[k]);prefix=mul(prefix,eq_at(pt[k],ch[k]));len=h;}assert(!memcmp(v,&o->final,sizeof(Cell)));assert(eq(o->next_n,lin(v[0].n0,v[0].n1,line)));assert(eq(o->next_d,lin(v[0].d0,v[0].d1,line)));free(v);}
static int same(const Result *a,const Result *b){return a->n==b->n&&!memcmp(a->msg,b->msg,a->n*4*sizeof(E))&&!memcmp(&a->final,&b->final,sizeof(Cell))&&eq(a->claim,b->claim)&&eq(a->next_n,b->next_n)&&eq(a->next_d,b->next_d);}
/* Construct the actual fraction-pair transition, not a new circuit.
 * Adjacent source rows become the two quadrants of the next layer. */
static Pair fused(Cell a){return (Pair){add(mul(a.n0,a.d1),mul(a.n1,a.d0)),mul(a.d0,a.d1)};}
static Layer parent(const Layer *l){assert(l->rows>=2);Layer p=*l;p.rows/=2;p.mixed=0;for(size_t k=0;k<p.nc;k++){const Chip *c=&l->c[k];Chip *d=&p.c[k];d->real=(c->real+1)/2;d->v=alloc(d->real*d->width,sizeof(Cell));for(size_t r=0;r<d->real;r++)for(size_t j=0;j<d->width;j++){Pair a=fused(c->v[(2*r)*c->width+j]),b=2*r+1<c->real?fused(c->v[(2*r+1)*c->width+j]):(Pair){Z,O};d->v[r*d->width+j]=(Cell){a.a,a.b,b.a,b.b};}}return p;}
static unsigned chain_test(void){unsigned count=0;for(unsigned seed=1;seed<=12;seed++){state=seed*167;size_t w[]={3,2,1},h[]={16,seed,seed%3};Layer layers[4];layers[0]=fixture(16,3,w,h,1);for(int i=1;i<4;i++)layers[i]=parent(&layers[i-1]);unsigned nc=lg(layers[0].cols);E p[MAX_BITS];for(unsigned j=0;j<nc+1;j++)p[j]=rand_e();E nn=Z,dd=Z;for(int i=3;i>=0;i--){Layer *l=&layers[i];unsigned n=lg(l->rows)+nc;E r[MAX_BITS];for(unsigned j=0;j<n;j++)r[j]=rand_e();E lam=rand_e(),line=rand_e(),cl=input_claim(l,p,lam);if(i<3)assert(eq(cl,add(mul(lam,nn),dd)));Result a=run(l,p,r,lam,cl,line,SPLIT);oracle(l,p,r,lam,line,&a);for(int m=1;m<=5;m++){Result b=run(l,p,r,lam,cl,line,m);assert(same(&a,&b));}nn=a.next_n;dd=a.next_d;memcpy(p,r,nc*sizeof(E));p[nc]=line;memcpy(p+nc+1,r+nc,(n-nc)*sizeof(E));count++;}for(int i=0;i<4;i++)release(&layers[i]);}return count;}
static void test(void){unsigned tests=0;for(int i=0;i<500;i++){E a=rand_e(),b=rand_e();assert(eq(mul(a,b),slow_mul(a,b)));}E max={{P-1,P-1,P-1,P-1,P-1}};assert(eq(mul(max,max),slow_mul(max,max)));for(unsigned seed=1;seed<=12;seed++)for(unsigned nr=1;nr<=4;nr++)for(int mixed=0;mixed<=1;mixed++){state=seed*101+nr;size_t rows=(size_t)1<<nr,w[]={3,2,1},h[]={rows,seed%(rows+1),seed%3?0:1};Layer l=fixture(rows,3,w,h,mixed);unsigned n=nr+lg(l.cols);E p[MAX_BITS],r[MAX_BITS];for(unsigned j=0;j<n;j++){p[j]=rand_e();r[j]=rand_e();}if(seed%4==0){p[n-1]=Z;r[n-1]=O;}if(seed%4==1)p[n-1]=O;if(seed%4==2)p[n-1]=from((P+1)/2);if(seed%4==3){p[n-1]=from(2);r[n-1]=from(inv(from(3)).x[0]);assert(zero(eq_at(p[n-1],r[n-1])));}E lam=seed==12?Z:rand_e(),line=rand_e(),cl=input_claim(&l,p,lam);Result a=run(&l,p,r,lam,cl,line,SPLIT);oracle(&l,p,r,lam,line,&a);for(int m=1;m<=5;m++){Result b=run(&l,p,r,lam,cl,line,m);assert(same(&a,&b));}release(&l);tests++;}fprintf(stderr,"%u dense-oracle layer fixtures, %u adjacent-layer checks, 500 independent multiplication comparisons\n",tests,chain_test());}
static double now(void){struct timespec t;assert(!clock_gettime(CLOCK_MONOTONIC,&t));return t.tv_sec+t.tv_nsec*1e-9;}
int main(int argc,char **argv){int reps=argc>1?atoi(argv[1]):3;unsigned seed=argc>2?(unsigned)strtoul(argv[2],NULL,10):1;test();if(reps==0)return 0;printf("shape,mixed,seed,round,mode,seconds,ext_mul,scalar_mul,ext_add,base_add,cache_builds,lazy_chip_rounds,skipped_cell_folds,materialized_cells\n");for(int shape=0;shape<3;shape++)for(int mixed=0;mixed<2;mixed++){size_t rows=shape==2?16384:shape?8192:4096,w[]={17,5,29,7},h[]={rows,rows/2+1,rows/8+1,0};if(shape==2){w[0]=2;w[1]=17;w[2]=29;w[3]=11;h[1]=257;h[2]=65;h[3]=1;}size_t w0[]={16},h0[]={rows};state=seed*1009+shape*31+mixed+1;Layer l=fixture(rows,shape?4:1,shape?w:w0,shape?h:h0,mixed);unsigned n=lg(l.rows)+lg(l.cols);E p[MAX_BITS],r[MAX_BITS];for(unsigned i=0;i<n;i++){p[i]=rand_e();r[i]=rand_e();}E lambda=rand_e(),line=rand_e(),claim=input_claim(&l,p,lambda);Result reference=run(&l,p,r,lambda,claim,line,SPLIT);for(int rep=0;rep<reps;rep++)for(int slot=0;slot<6;slot++){int mode=(slot+rep+seed)%6;memset(&ct,0,sizeof(ct));double t=now();Result a=run(&l,p,r,lambda,claim,line,mode);double dt=now()-t;Counts counts=ct;assert(same(&a,&reference));printf("%d,%d,%u,%d,%d,%.9f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",shape,mixed,seed,rep,mode,dt,(unsigned long long)counts.em,(unsigned long long)counts.sm,(unsigned long long)counts.ea,(unsigned long long)counts.fa,(unsigned long long)counts.cache_builds,(unsigned long long)counts.lazy_rounds,(unsigned long long)counts.skip_cells,(unsigned long long)counts.materialized);fflush(stdout);}release(&l);}return 0;}
