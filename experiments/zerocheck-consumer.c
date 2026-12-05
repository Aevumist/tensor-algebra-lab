/* Independent, synthetic arithmetic for a source-anchored gated carry subcircuit.
 * No proof-system integration or production trace. Fixed test challenges. */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#define P UINT32_C(2130706433)
#define W 13
#define K 16
#define MAXD 20
#define MODES 10
#define MAXFEAT 6
typedef uint32_t F;
typedef struct {F x[5];} E;
typedef struct {uint64_t fm,fa,sm,ea,em,wide_products,wide_reductions,features,cache_rounds;} Counts;
static Counts ct;
#ifdef COUNT
#define I(x) (++ct.x)
#define A(x,n) (ct.x+=(n))
#else
#define I(x) ((void)0)
#define A(x,n) ((void)0)
#endif
static const E Z={{0}},O={{1}};
static inline F addf(F a,F b){I(fa);F x=a+b;return x>=P?x-P:x;}
static inline F subf(F a,F b){I(fa);return a>=b?a-b:a+P-b;}
static inline F mulf(F a,F b){I(fm);return (F)((uint64_t)a*b%P);}
static inline E add(E a,E b){I(ea);for(int k=0;k<5;k++){F x=a.x[k]+b.x[k];a.x[k]=x>=P?x-P:x;}return a;}
static inline E sub(E a,E b){I(ea);for(int k=0;k<5;k++)a.x[k]=a.x[k]>=b.x[k]?a.x[k]-b.x[k]:a.x[k]+P-b.x[k];return a;}
static inline E scale(E a,F b){I(sm);for(int k=0;k<5;k++)a.x[k]=(F)((uint64_t)a.x[k]*b%P);return a;}
static inline E mul(E a,E b){I(em);F z[9];
#define M(i,j) ((uint64_t)a.x[i]*b.x[j])
 z[0]=M(0,0)%P; z[1]=(M(0,1)+M(1,0))%P; z[2]=(M(0,2)+M(1,1)+M(2,0))%P;
 z[3]=(M(0,3)+M(1,2)+M(2,1)+M(3,0))%P;
 F u=(M(0,4)+M(1,3)+M(2,2)+M(3,1))%P,v=M(4,0)%P;z[4]=u+v>=P?u+v-P:u+v;
 z[5]=(M(1,4)+M(2,3)+M(3,2)+M(4,1))%P;z[6]=(M(2,4)+M(3,3)+M(4,2))%P;
 z[7]=(M(3,4)+M(4,3))%P;z[8]=M(4,4)%P;
#undef M
 for(int k=8;k>=5;k--){F x=z[k-5]+z[k];z[k-5]=x>=P?x-P:x;z[k-3]=z[k-3]>=z[k]?z[k-3]-z[k]:z[k-3]+P-z[k];}
 E out;memcpy(out.x,z,sizeof(out.x));return out;}
static int equal(E a,E b){return memcmp(&a,&b,sizeof(E))==0;}
static int zero(E a){return equal(a,Z);}
static E lift(F a){return (E){{a,0,0,0,0}};}
static F powf_(F a,uint32_t b){F r=1;while(b){if(b&1)r=mulf(r,a);b>>=1;if(b)a=mulf(a,a);}return r;}
static F invf(F a){assert(a);return powf_(a,P-2);}
static E powe(E a,uint32_t b){E r=O;while(b){if(b&1)r=mul(r,a);b>>=1;if(b)a=mul(a,a);}return r;}
static E inve(E a){assert(!zero(a));E r=O;for(int i=4;i>=0;i--){if(i!=4)r=powe(r,P);r=mul(r,powe(a,i?P-1:P-2));}assert(equal(mul(a,r),O));return r;}
static E lin(E a,E b,E t){return add(a,mul(t,sub(b,a)));}
static E horner(const E *a,size_t n,E x){E r=Z;while(n)r=add(mul(r,x),a[--n]);return r;}
static void *mem(size_t n,size_t s){void *p=calloc(n?n:1,s);assert(p);return p;}
static size_t minz(size_t a,size_t b){return a<b?a:b;}
static uint64_t rngstate=1;
static F rnd(void){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return (F)(rngstate%P);}
static E rnde(void){E e;for(int i=0;i<5;i++)e.x[i]=rnd();return e;}
static F inv256,inv16,omega,root[16],ri[16],tw[2][16],untw[2][16],pts[32],lw[32][16],qinv[2],diffinv,lag4[4][4];
static int rev4(int x){return ((x&1)<<3)|((x&2)<<1)|((x&4)>>1)|((x&8)>>3);}
/* 16-point natural order DFT. Roots of unity and cosets match pinned p3. */
static void ntt(F a[16],const F rt[16]){for(int i=0;i<16;i++){int j=rev4(i);if(i<j){F v=a[i];a[i]=a[j];a[j]=v;}}
 for(int m=2;m<=16;m*=2)for(int i=0;i<16;i+=m)for(int j=0;j<m/2;j++){F u=a[i+j],v=a[i+j+m/2];if(j)v=mulf(v,rt[j*16/m]);a[i+j]=addf(u,v);a[i+j+m/2]=subf(u,v);}}
static void lag_basis(F x,F out[16]){for(int b=0;b<16;b++){F num=1,den=1;for(int j=0;j<16;j++)if(j!=b){num=mulf(num,subf(x,root[j]));den=mulf(den,subf(root[b],root[j]));}out[b]=mulf(num,invf(den));}}
static void plan(void){omega=UINT32_C(0x8dbd69c);inv16=invf(16);inv256=invf(256);assert(powf_(omega,16)==1&&powf_(omega,8)==P-1);
 for(int j=0;j<16;j++){root[j]=powf_(omega,j);ri[j]=powf_(omega,(16-j)%16);}
 for(int c=0;c<2;c++){F g=c?9:3;for(int j=0;j<16;j++){tw[c][j]=mulf(powf_(g,j),inv16);untw[c][j]=mulf(powf_(invf(g),j),inv16);pts[c*16+j]=mulf(g,root[j]);lag_basis(pts[c*16+j],lw[c*16+j]);}qinv[c]=invf(subf(powf_(g,16),1));}
 diffinv=invf(subf(powf_(9,16),powf_(3,16)));
 const F xs[4]={0,1,2,4};for(int j=0;j<4;j++){F a[4]={1,0,0,0},d=1;int n=1;for(int k=0;k<4;k++)if(k!=j){F b[4]={0};for(int t=0;t<n;t++){b[t]=subf(b[t],mulf(a[t],xs[k]));b[t+1]=addf(b[t+1],a[t]);}memcpy(a,b,sizeof(a));n++;d=mulf(d,subf(xs[j],xs[k]));}d=invf(d);for(int t=0;t<4;t++)lag4[j][t]=mulf(a[t],d);}}
/* Strong dense comparator, four raw products safely fit in u64 since p<2^31.
 * Include every product, group reduction, and final group accumulation. */
static F dotwide(const F *a,const F *b,size_t n){F s=0;for(size_t i=0;i<n;){uint64_t u=0;size_t e=minz(i+4,n);for(;i<e;i++){A(wide_products,1);u+=(uint64_t)a[i]*b[i];}I(wide_reductions);s=addf(s,(F)(u%P));}return s;}
static void eval_cosets(const F *in,size_t real,F out[32],int dense){if(dense){for(int j=0;j<32;j++)out[j]=dotwide(in,lw[j],real);return;}F a[16]={0};memcpy(a,in,real*sizeof(F));ntt(a,ri);for(int c=0;c<2;c++){F y[16];for(int j=0;j<16;j++)y[j]=mulf(a[j],tw[c][j]);ntt(y,root);memcpy(out+c*16,y,sizeof(y));}}
/* Exact source-anchored carry features (four affine-free linear forms).
 * The optional sixth feature a0 serves a separate synthetic affine constraint. */
static void feature_f(const F *t,F *o,int affine){I(features);o[0]=t[12];F carry=0;for(int j=0;j<4;j++){carry=mulf(addf(subf(addf(t[j],t[4+j]),t[8+j]),carry),inv256);o[1+j]=carry;}if(affine)o[5]=t[0];}
static void feature_e(const E *t,E *o,int affine){I(features);o[0]=t[12];E carry=Z;for(int j=0;j<4;j++){carry=scale(add(sub(add(t[j],t[4+j]),t[8+j]),carry),inv256);o[1+j]=carry;}if(affine)o[5]=t[0];}
static E eval_cf(const F *v,const E coeff[6],int affine){E s=Z;F g=v[0];for(int j=0;j<5;j++){F c=v[j==4?0:j+1];s=add(s,scale(coeff[j],mulf(g,mulf(c,subf(c,1)))));}if(affine)s=add(s,scale(coeff[5],subf(v[5],17)));return s;}
static E eval_ce(const E *v,const E coeff[6],int affine){E s=Z,g=v[0];for(int j=0;j<5;j++){E c=v[j==4?0:j+1];s=add(s,mul(coeff[j],mul(g,mul(c,sub(c,O)))));}if(affine)s=add(s,mul(coeff[5],sub(v[5],lift(17))));return s;}
static E eval_raw_f(const F *v,const E c[6],int affine){F f[MAXFEAT];feature_f(v,f,affine);return eval_cf(f,c,affine);}
static E eval_raw_e(const E *v,const E c[6],int affine){E f[MAXFEAT];feature_e(v,f,affine);return eval_ce(f,c,affine);}
static E eqbit(E z,E x){return add(sub(O,z),mul(x,sub(add(z,z),O)));}
static E weight_at(const E *z,int n,size_t i){E e=O;for(int k=0;k<n;k++)e=mul(e,(i>>k)&1?z[k]:sub(O,z[k]));return e;}
static void eq_rec(E *out,const E *z,int d,size_t offset,size_t n,E factor){if(offset>=n)return;if(!d){out[offset]=factor;return;}size_t half=(size_t)1<<(d-1);E hi=mul(factor,z[d-1]);eq_rec(out,z,d-1,offset,n,sub(factor,hi));if(offset+half<n)eq_rec(out,z,d-1,offset+half,n,hi);}
static E *eq_prefix(const E *z,int n,size_t count){E *a=mem(count,sizeof(E));eq_rec(a,z,n,0,count,O);return a;}
/* Inverse DFT for extension coefficients, expressed as five base transforms. */
static void transform_e16(const E in[16],E out[16],int coset){for(int k=0;k<5;k++){F a[16];for(int j=0;j<16;j++)a[j]=in[j].x[k];ntt(a,ri);for(int j=0;j<16;j++)out[j].x[k]=mulf(a[j],coset<0?inv16:untw[coset][j]);}}
static void recover_inner(const E av[32],const E gv[16],E out[46]){E v[2][16],r[2][16],g[16];memset(out,0,46*sizeof(E));for(int c=0;c<2;c++){for(int j=0;j<16;j++)v[c][j]=scale(av[c*16+j],qinv[c]);transform_e16(v[c],r[c],c);}F g16=powf_(3,16);
 for(int k=0;k<16;k++){E hi=scale(sub(r[1][k],r[0][k]),diffinv),lo=sub(r[0][k],scale(hi,g16));if(k>=14)assert(zero(hi));out[k]=sub(out[k],lo);out[k+16]=add(out[k+16],lo);if(k<14){out[k+16]=sub(out[k+16],hi);out[k+32]=add(out[k+32],hi);}}
 transform_e16(gv,g,-1);for(int j=0;j<16;j++)out[j]=add(out[j],g[j]);}
static void lag_e(E r,E out[16]){for(int b=0;b<16;b++){E t=Z;for(int k=15;k>=0;k--)t=add(mul(t,r),lift(mulf(ri[(b*k)%16],inv16)));out[b]=t;}}
static void poly4(const E v[4],E h[4]){for(int k=0;k<4;k++){h[k]=Z;for(int j=0;j<4;j++)h[k]=add(h[k],scale(v[j],lag4[j][k]));}}
static void weighted_poly(const E h[4],E pref,E z,E p[5]){E a=mul(pref,sub(O,z)),b=mul(pref,sub(add(z,z),O));p[0]=mul(a,h[0]);for(int k=1;k<4;k++)p[k]=add(mul(a,h[k]),mul(b,h[k-1]));p[4]=mul(b,h[3]);}
/* Dense/FFT raw, projected FFT only, projected persistent suffix, and cached singleton. */
enum {DENSE=0,FFT=1,PROJECT_SKIP=2,PROJECT=3,CACHE=4,HIGH_FIRST=5,HIGH_CACHE=6,SKIP_CACHE=7,CONTROL=8,PROJECT_DENSE=9};
typedef struct {size_t h;int d,affine;F *t;E z[MAXD],r[MAXD],beta[W],coeff[6],r0;} Fixture;
typedef struct {E skip[61];E round[MAXD][5];E opening[W];E claim;E closing;int n;} Result;
static Fixture fixture(size_t h,int d,int affine,int boundary,uint64_t seed){assert(d>=5&&d<=MAXD&&h>0&&h<=((size_t)1<<d));rngstate=seed;Fixture f={.h=h,.d=d,.affine=affine};f.t=mem(h*W,sizeof(F));for(size_t i=0;i<h;i++){F *v=f.t+i*W;unsigned carry=0;for(int j=0;j<4;j++){v[j]=(affine&&j==0)?17:rnd()%256;v[4+j]=rnd()%256;unsigned a=v[j]+v[4+j]+carry;v[8+j]=a&255;carry=a>>8;}v[12]=rnd()&1;}
 for(int i=0;i<d;i++){f.z[i]=rnde();f.r[i]=rnde();}for(int j=0;j<W;j++)f.beta[j]=rnde();for(int j=0;j<6;j++)f.coeff[j]=rnde();f.r0=rnde();if(boundary==1){f.r0=lift(root[7]);f.z[4]=Z;f.r[4]=O;}if(boundary==2){f.z[0]=O;f.r0=lift(root[0]);f.z[4]=O;f.r[4]=Z;}if(boundary==3){f.r0=Z;f.z[5]=Z;f.r[5]=O;}return f;}
static E bval(const F *v,const E beta[W]){E s=Z;for(int j=0;j<W;j++)s=add(s,scale(beta[j],v[j]));return s;}
static void compute(const Fixture *f,int mode,Result *res){memset(res,0,sizeof(*res));if(mode==CONTROL)mode=PROJECT_SKIP;int affine=f->affine,fw=affine?6:5,proj=mode>=PROJECT&&mode<=HIGH_CACHE,skipproj=mode>=PROJECT_SKIP,sw=skipproj?fw:W,w=proj?fw:W;int use_cache=mode==CACHE||mode==HIGH_CACHE||mode==SKIP_CACHE;size_t real=f->h,nblk=(real+15)/16;int dim=f->d-4;res->n=dim;E c0=affine?scale(f->coeff[5],P-17):Z;
 E *eqhi=eq_prefix(f->z+4,dim,nblk), *brows=mem(real,sizeof(E));F *features=skipproj?mem(real*fw,sizeof(F)):NULL;
 E av[32]={0},gv[16]={0},inner[46],eqlo[16],eqcoef[16],lag[16];
 for(int b=0;b<16;b++){eqlo[b]=weight_at(f->z,4,b);}
 transform_e16(eqlo,eqcoef,-1);
 for(size_t i=0;i<real;i++){const F *v=f->t+i*W;brows[i]=bval(v,f->beta);if(skipproj)feature_f(v,features+i*fw,affine);}
 for(size_t x=0;x<nblk;x++){size_t base=x*16,rr=minz(16,real-base);F values[32][W];for(int c=0;c<sw;c++){F in[16],out[32];for(size_t b=0;b<rr;b++)in[b]=skipproj?features[(base+b)*fw+c]:f->t[(base+b)*W+c];eval_cosets(in,rr,out,mode==DENSE||mode==PROJECT_DENSE);for(int j=0;j<32;j++)values[j][c]=out[j];}
 for(size_t b=0;b<rr;b++)gv[b]=add(gv[b],mul(brows[base+b],eqhi[x]));
 for(int j=0;j<32;j++){E c=skipproj?eval_cf(values[j],f->coeff,affine):eval_raw_f(values[j],f->coeff,affine);F pad=0;for(size_t b=rr;b<16;b++)pad=addf(pad,lw[j][b]);av[j]=add(av[j],mul(sub(c,scale(c0,pad)),eqhi[x]));}}
 recover_inner(av,gv,inner);for(int i=0;i<16;i++)for(int j=0;j<46;j++)res->skip[i+j]=add(res->skip[i+j],mul(eqcoef[i],inner[j]));
 E norm=horner(inner,46,f->r0),pref=horner(eqcoef,16,f->r0);res->claim=Z;for(int j=0;j<61;j+=16)res->claim=add(res->claim,res->skip[j]);res->claim=scale(res->claim,16);
 lag_e(f->r0,lag);E rho=Z;for(size_t b=(real-1)%16+1;b<16;b++)rho=add(rho,lag[b]);
 E *t=mem(nblk*w,sizeof(E)),*bs=mem(nblk,sizeof(E));
 for(size_t x=0;x<nblk;x++){size_t base=x*16,rr=minz(16,real-base);for(size_t b=0;b<rr;b++){for(int c=0;c<w;c++){F v=proj?features[(base+b)*fw+c]:f->t[(base+b)*W+c];t[x*w+c]=add(t[x*w+c],scale(lag[b],v));}if(proj)bs[x]=add(bs[x],mul(lag[b],brows[base+b]));}if(!proj)for(int c=0;c<W;c++)bs[x]=add(bs[x],mul(f->beta[c],t[x*w+c]));}
 free(features);free(eqhi);free(brows);real=nblk;
 int cached=0;E resp[4]={Z,Z,Z,Z};E start_scale=O; /* response stores coefficients in u=1-X, already includes initial pad correction. */
 for(int j=0;j<dim;j++){E z=f->z[4+j],r=f->r[4+j];int rem=dim-j-1;size_t pairs=(real+1)/2;E *eqs=eq_prefix(f->z+5+j,rem,pairs);E h[4];
 if(use_cache&&real==1&&dim-j>=2){if(!cached){E v[MAXFEAT];if(proj){memcpy(v,t,fw*sizeof(E));}else{feature_e(t,v,affine);}resp[1]=add(bs[0],mul(c0,sub(O,rho)));if(affine)resp[1]=add(resp[1],mul(f->coeff[5],v[5]));for(int q=0;q<5;q++){E c=v[q==4?0:q+1],p=mul(f->coeff[q],mul(v[0],c));resp[2]=sub(resp[2],p);resp[3]=add(resp[3],mul(p,c));}cached=1;}
  I(cache_rounds);/* H(X)=eq_rest[0]*sum_j response[j]*(1-X)^j. */
  h[0]=mul(eqs[0],add(add(resp[1],resp[2]),resp[3]));h[1]=mul(eqs[0],sub(Z,add(resp[1],add(scale(resp[2],2),scale(resp[3],3)))));h[2]=mul(eqs[0],add(resp[2],scale(resp[3],3)));h[3]=mul(eqs[0],sub(Z,resp[3]));
 }else if(cached){/* Last round still uses cached response. */I(cache_rounds);h[0]=mul(eqs[0],add(add(resp[1],resp[2]),resp[3]));h[1]=mul(eqs[0],sub(Z,add(resp[1],add(scale(resp[2],2),scale(resp[3],3)))));h[2]=mul(eqs[0],add(resp[2],scale(resp[3],3)));h[3]=mul(eqs[0],sub(Z,resp[3]));
 }else{E v[4]={Z,Z,Z,Z};F xs[4]={0,1,2,4};int missing=pairs<=8?-1:zero(z)?0:1;for(size_t i=0;i<pairs;i++){size_t lo=i*2,hi=lo+1;E p0=lo==real-1?rho:Z,p1=hi==real-1?rho:hi>=real?O:Z;
  E low[W],slope[W];for(int c=0;c<w;c++){low[c]=t[lo*w+c];slope[c]=sub(hi<real?t[hi*w+c]:Z,low[c]);}E fl[MAXFEAT],fd[MAXFEAT];if(proj){memcpy(fl,low,fw*sizeof(E));memcpy(fd,slope,fw*sizeof(E));}else{feature_e(low,fl,affine);feature_e(slope,fd,affine);}E bl=bs[lo],bd=sub(hi<real?bs[hi]:Z,bl),pd=sub(p1,p0);
  for(int a=0;a<4;a++)if(a!=missing){F x=xs[a];E row[MAXFEAT];for(int c=0;c<fw;c++)row[c]=x?add(fl[c],scale(fd[c],x)):fl[c];E cv=eval_ce(row,f->coeff,affine);E bv=x?add(bl,scale(bd,x)):bl;E pv=x?add(p0,scale(pd,x)):p0;v[a]=add(v[a],mul(eqs[i],sub(add(cv,bv),mul(c0,pv))));}}
 if(missing==0)v[0]=norm;else if(missing==1)v[1]=mul(sub(norm,mul(sub(O,z),v[0])),inve(z));poly4(v,h);}
 weighted_poly(h,pref,z,res->round[j]);assert(equal(add(res->round[j][0],horner(res->round[j],5,O)),mul(pref,norm)));norm=horner(h,4,r);pref=mul(pref,eqbit(z,r));
 if(cached){E s=sub(O,r),s2=mul(s,s);resp[1]=mul(resp[1],s);resp[2]=mul(resp[2],s2);resp[3]=mul(resp[3],mul(s2,s));start_scale=mul(start_scale,s);}
 else{for(size_t i=0;i<pairs;i++){size_t lo=i*2,hi=lo+1;for(int c=0;c<w;c++)t[i*w+c]=lin(t[lo*w+c],hi<real?t[hi*w+c]:Z,r);bs[i]=lin(bs[lo],hi<real?bs[hi]:Z,r);}rho=real&1?lin(rho,O,r):mul(r,rho);real=pairs;}
 free(eqs);}
 res->closing=mul(pref,norm);
 if(!proj){for(int c=0;c<W;c++)res->opening[c]=cached?mul(t[c],start_scale):t[c];}
 else{ /* Original columns are not discarded. Contract the original base cells once,
          * with the final Lagrange x Boolean product weights. */
 E *wh=eq_prefix(f->r+4,dim,nblk);if(mode==HIGH_FIRST||mode==HIGH_CACHE){E acc[16][W]={0};for(size_t x=0;x<nblk;x++){size_t base=x*16,rr=minz(16,f->h-base);for(size_t b=0;b<rr;b++)for(int c=0;c<W;c++)acc[b][c]=add(acc[b][c],scale(wh[x],f->t[(base+b)*W+c]));}for(int b=0;b<16;b++)for(int c=0;c<W;c++)res->opening[c]=add(res->opening[c],mul(lag[b],acc[b][c]));}else{for(size_t x=0;x<nblk;x++){size_t base=x*16,rr=minz(16,f->h-base);for(size_t b=0;b<rr;b++){E wt=mul(wh[x],lag[b]);for(int c=0;c<W;c++)res->opening[c]=add(res->opening[c],scale(wt,f->t[(base+b)*W+c]));}}}free(wh);}
 if(cached&&proj){/* Independently bind cached channels to the deferred raw openings. */E fs[MAXFEAT];feature_e(res->opening,fs,affine);for(int c=0;c<w;c++)assert(equal(fs[c],mul(t[c],start_scale)));}
 free(t);free(bs);}
/* Independent evaluation of the actual degree<=60 first message at 64 distinct
 * base points. Does not use quotient interpolation or the FFT kernel. */
static void oracle(const Fixture *f,const Result *res){size_t nb=(f->h+15)/16;int dim=f->d-4;E c0=f->affine?scale(f->coeff[5],P-17):Z;
 E domainclaim=Z;for(size_t i=0;i<f->h;i++)domainclaim=add(domainclaim,mul(weight_at(f->z,f->d,i),bval(f->t+i*W,f->beta)));assert(equal(domainclaim,res->claim));
 for(F x=0;x<64;x++){F L[16];lag_basis(x,L);E e=Z,s=Z;for(int b=0;b<16;b++)e=add(e,scale(weight_at(f->z,4,b),L[b]));for(size_t q=0;q<nb;q++){size_t rr=minz(16,f->h-q*16);F row[W]={0},pad=0;for(int c=0;c<W;c++)for(size_t b=0;b<rr;b++)row[c]=addf(row[c],mulf(L[b],f->t[(q*16+b)*W+c]));for(size_t b=rr;b<16;b++)pad=addf(pad,L[b]);E h=sub(add(eval_raw_f(row,f->coeff,f->affine),bval(row,f->beta)),scale(c0,pad));s=add(s,mul(weight_at(f->z+4,dim,q),h));}assert(equal(horner(res->skip,61,lift(x)),mul(e,s)));}
 /* Direct full-cube binary suffix oracle: evaluate every sample, every padded row,
  * and every raw column without sharing the three-sample reconstruction. */
 E lag[16];lag_e(f->r0,lag);size_t nr=(size_t)1<<dim;E *t=mem(nr*W,sizeof(E)),*pad=mem(nr,sizeof(E));for(size_t i=0;i<nr;i++)for(int b=0;b<16;b++){size_t row=i*16+b;if(row>=f->h)pad[i]=add(pad[i],lag[b]);else for(int c=0;c<W;c++)t[i*W+c]=add(t[i*W+c],scale(lag[b],f->t[row*W+c]));}
 E pref=Z;for(int b=0;b<16;b++)pref=add(pref,mul(weight_at(f->z,4,b),lag[b]));
 for(int j=0;j<dim;j++){for(F x=0;x<=4;x++){E s=Z;for(size_t i=0;i<nr/2;i++){E row[W],B=Z;for(int c=0;c<W;c++){row[c]=lin(t[(2*i)*W+c],t[(2*i+1)*W+c],lift(x));B=add(B,mul(row[c],f->beta[c]));}E h=sub(add(eval_raw_e(row,f->coeff,f->affine),B),mul(c0,lin(pad[2*i],pad[2*i+1],lift(x))));s=add(s,mul(weight_at(f->z+5+j,dim-j-1,i),h));}assert(equal(horner(res->round[j],5,lift(x)),mul(mul(pref,eqbit(f->z[j+4],lift(x))),s)));}
 E r=f->r[4+j];for(size_t i=0;i<nr/2;i++){for(int c=0;c<W;c++)t[i*W+c]=lin(t[(2*i)*W+c],t[(2*i+1)*W+c],r);pad[i]=lin(pad[2*i],pad[2*i+1],r);}nr/=2;pref=mul(pref,eqbit(f->z[j+4],r));}
 for(int c=0;c<W;c++){assert(equal(t[c],res->opening[c]));}
 E B=Z;for(int c=0;c<W;c++)B=add(B,mul(t[c],f->beta[c]));assert(equal(res->closing,mul(pref,sub(add(eval_raw_e(t,f->coeff,f->affine),B),mul(c0,pad[0])))));free(t);free(pad);}
static int same(const Result *a,const Result *b){return memcmp(a,b,sizeof(*a))==0;}
static void check(void){F in[16],v[32],w[32];rngstate=69;unsigned transforms=0,cases=0;for(size_t rr=1;rr<=16;rr++){for(int i=0;i<24;i++){for(size_t j=0;j<rr;j++)in[j]=i<16?(j==(size_t)i):rnd();eval_cosets(in,rr,v,1);eval_cosets(in,rr,w,0);assert(!memcmp(v,w,sizeof(v)));transforms++;}}
 size_t hs[]={1,2,15,16,17,31,32,33,63,64,65,95};for(int a=0;a<2;a++)for(int b=0;b<4;b++)for(size_t i=0;i<sizeof(hs)/sizeof(*hs);i++){Fixture f=fixture(hs[i],7,a,b,123+i+17*b+111*a);Result r,t;compute(&f,DENSE,&r);oracle(&f,&r);for(int m=1;m<MODES;m++){compute(&f,m,&t);assert(same(&r,&t));}free(f.t);cases++;}fprintf(stderr,"verified %u complete transform cases; %u full skip+binary cases with independent oracle\n",transforms,cases);}
static double now(void){struct timespec t;assert(!clock_gettime(CLOCK_MONOTONIC,&t));return t.tv_sec+t.tv_nsec*1e-9;}
static volatile F sink;
int main(int argc,char **argv){plan();check();int repeats=argc>1?atoi(argv[1]):3;uint64_t seed=argc>2?strtoull(argv[2],NULL,10):1;assert(repeats>0&&repeats<=30);
 size_t hs[]={32,4093,32768};int ds[]={18,14,15};
 puts("height,dim,affine,round,mode,seconds,fm,fa,sm,ea,em,wide_products,wide_reductions,features,cache_rounds");for(int a=0;a<2;a++)for(int k=0;k<3;k++){Fixture f=fixture(hs[k],ds[k],a,0,seed+100*k+1000*a);Result ref,r;compute(&f,FFT,&ref);for(int j=0;j<repeats;j++)for(int q=0;q<MODES;q++){int m=(q+j+(int)(seed%MODES))%MODES;memset(&ct,0,sizeof(ct));double s=now();compute(&f,m,&r);double elapsed=now()-s;assert(same(&r,&ref));sink^=r.opening[0].x[0];printf("%zu,%d,%d,%d,%d,%.9f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",f.h,f.d,a,j,m,elapsed,(unsigned long long)ct.fm,(unsigned long long)ct.fa,(unsigned long long)ct.sm,(unsigned long long)ct.ea,(unsigned long long)ct.em,(unsigned long long)ct.wide_products,(unsigned long long)ct.wide_reductions,(unsigned long long)ct.features,(unsigned long long)ct.cache_rounds);}free(f.t);}return 0;}
