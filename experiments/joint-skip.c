/* Independent public ExtAlu skip consumer; synthetic valid rows, no prover integration. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <inttypes.h>
#define P UINT32_C(2130706433)
#define W 100
#define N 84
#define J 32
#define D 16
#define MODES 5
#define MAX(a,b) ((a)>(b)?(a):(b))
typedef uint32_t F;
typedef struct{F x[5];} E;
typedef struct{uint64_t mul,add,wide,red,fft,terms,skipped,linear_checks;} Count;
static Count ct;
#ifdef COUNT
#define INC(x,n) (ct.x+=(n))
#else
#define INC(x,n) ((void)0)
#endif
static const E zero={{0}},one={{1}};
static F fadd(F a,F b){INC(add,1);uint32_t c=a+b;return c>=P?c-P:c;}
static F fsub(F a,F b){INC(add,1);return a>=b?a-b:a+P-b;}
static F fm(F a,F b){INC(mul,1);return (uint64_t)a*b%P;}
static F powf_(F a,uint64_t n){F b=1;while(n){if(n&1)b=fm(b,a);a=fm(a,a);n>>=1;}return b;}
static F inv(F a){assert(a);return powf_(a,P-2);}
static E add(E a,E b){for(int i=0;i<5;i++)a.x[i]=fadd(a.x[i],b.x[i]);return a;}
static E sub(E a,E b){for(int i=0;i<5;i++)a.x[i]=fsub(a.x[i],b.x[i]);return a;}
static E scale(E a,F b){for(int i=0;i<5;i++)a.x[i]=fm(a.x[i],b);return a;}
static E lift(F a){return (E){{a,0,0,0,0}};}
/* Shared strong wide convolution: <=4 raw products per uint64 group. */
static F wide_reduce(uint64_t a){INC(red,1);return a%P;}
static E mul(E a,E b){F t[9]={0};for(int k=0;k<9;k++){uint64_t s=0;int n=0;for(int i=0;i<5;i++){int j=k-i;if(j<0||j>=5)continue;s+=(uint64_t)a.x[i]*b.x[j];INC(wide,1);if(++n==4){t[k]=fadd(t[k],wide_reduce(s));s=0;n=0;}}if(n)t[k]=fadd(t[k],wide_reduce(s));}for(int k=8;k>=5;k--){t[k-5]=fadd(t[k-5],t[k]);t[k-3]=fsub(t[k-3],t[k]);}E r;memcpy(r.x,t,20);return r;}
static int eqe(E a,E b){return !memcmp(&a,&b,sizeof(a));}
static uint64_t rng=1;
static F randomf(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng%P;}
static E randome(void){E a;for(int i=0;i<5;i++)a.x[i]=randomf();return a;}
static F root[16],iroot[16],tw[2][16],untw[2][16],cs[2],iv16,ivdiff,ivvan[2];
static void ntt(F a[16],const F r[16]){INC(fft,1);for(int i=1,j=0;i<16;i++){int b=8;while(j&b){j^=b;b>>=1;}j^=b;if(i<j){F t=a[i];a[i]=a[j];a[j]=t;}}for(int l=2;l<=16;l*=2)for(int i=0;i<16;i+=l){F u=a[i],v=a[i+l/2];a[i]=fadd(u,v);a[i+l/2]=fsub(u,v);for(int j=1;j<l/2;j++){u=a[i+j];v=fm(a[i+j+l/2],r[j*16/l]);a[i+j]=fadd(u,v);a[i+j+l/2]=fsub(u,v);}}}
static void plan(void){F w=powf_(3,(P-1)/16);assert(w==0x8dbd69c);iv16=inv(16);for(int i=0;i<16;i++){root[i]=powf_(w,i);iroot[i]=powf_(w,(16-i)%16);}for(int c=0;c<2;c++){F g=powf_(3,c+1);cs[c]=powf_(g,16);ivvan[c]=inv(fsub(cs[c],1));for(int i=0;i<16;i++){tw[c][i]=fm(iv16,powf_(g,i));untw[c][i]=fm(iv16,powf_(inv(g),i));}}ivdiff=inv(fsub(cs[1],cs[0]));}
static void transform(const F in[16],F out[32],int nc){F a[16];memcpy(a,in,64);ntt(a,iroot);for(int c=0;c<nc;c++){F b[16];for(int i=0;i<16;i++)b[i]=fm(a[i],tw[c][i]);ntt(b,root);memcpy(out+16*c,b,64);}}
static void ecoef(const E in[16],E out[16],int c){for(int k=0;k<5;k++){F a[16];for(int i=0;i<16;i++)a[i]=in[i].x[k];ntt(a,iroot);for(int i=0;i<16;i++)out[i].x[k]=fm(a[i],c<0?iv16:untw[c][i]);}}
static E horner(const E *p,int n,E x){E z=zero;for(int i=n-1;i>=0;i--)z=add(mul(z,x),p[i]);return z;}
static F lagbase(F x,int i){/* independent Lagrange product on the 16 nodes */
 F n=1,d=1;for(int j=0;j<16;j++)if(j!=i){n=fm(n,fsub(x,root[j]));d=fm(d,fsub(root[i],root[j]));}return fm(n,inv(d));}
static void lage(E x,E l[16]){for(int i=0;i<16;i++){E n=one;F d=1;for(int j=0;j<16;j++)if(j!=i){n=mul(n,sub(x,lift(root[j])));d=fm(d,fsub(root[i],root[j]));}l[i]=scale(n,inv(d));}}
static void ring(const F*a,const F*b,F*out){E A,B;memcpy(A.x,a,20);memcpy(B.x,b,20);E r=mul(A,B);memcpy(out,r.x,20);}
/* Each entry: out[5], in1[5], in2[5], add,sub,mul,div,div_active,div_soundness, 3 addresses,mult. */
static void make_row(F *t,int shape,size_t row,int entry){int op;switch(shape){case 0:op=(row+entry)%4;break;case 1:op=randomf()%4;break;case 2:op=((row/16)+entry)%4;break;case 3:op=(row+entry)%2?2:0;break;default:op=2;break;}for(int j=0;j<15;j++)t[j]=randomf();t[15+op]=1;for(int j=21;j<25;j++)t[j]=randomf();F *o=t,*a=t+5,*b=t+10;if(op==0)for(int j=0;j<5;j++)o[j]=fadd(a[j],b[j]);else if(op==1)for(int j=0;j<5;j++)o[j]=fsub(a[j],b[j]);else if(op==2)ring(a,b,o);else {int kind=(row+entry)%5;t[19]=kind!=0;t[20]=kind==2;if(t[19]+t[20])ring(b,o,a);}}
static void raw_features(const F*t,F x[21]){memcpy(x,t,15*4);for(int i=0;i<4;i++)x[15+i]=t[15+i];x[19]=fadd(t[19],t[20]);x[20]=fadd(fadd(t[15],t[16]),fadd(t[17],t[18]));}
/* Assertion order matches the source, including sign from left-minus-right. */
static void ring_ref(const F *a,const F *b,F *out){F t[9]={0};for(int i=0;i<5;i++)for(int j=0;j<5;j++)t[i+j]=fadd(t[i+j],fm(a[i],b[j]));for(int i=8;i>=5;i--){t[i-5]=fadd(t[i-5],t[i]);t[i-3]=fsub(t[i-3],t[i]);}memcpy(out,t,20);}
static void residual(const F*x,F *r){const F*o=x,*a=x+5,*b=x+10;F ab[5],bo[5];ring_ref(a,b,ab);ring_ref(b,o,bo);r[0]=fm(x[20],fsub(x[20],1));for(int j=0;j<5;j++){r[1+j]=fm(x[15],fsub(fadd(a[j],b[j]),o[j]));r[6+j]=fm(x[16],fsub(a[j],fadd(b[j],o[j])));r[11+j]=fm(x[17],fsub(ab[j],o[j]));r[16+j]=fm(x[19],fsub(a[j],bo[j]));}}
/* ExtAlu multiplication is in1*in2 - out (unlike BaseAlu). */
typedef struct{int kind[5];F constant[5];} Gate;
static int classify(const F a[16],F *constant){*constant=a[0];for(int i=1;i<16;i++)if(a[i]!=a[0])return 2;return a[0]?1:0;}
static const int goff[5]={20,15,16,17,19};
static const int rstart[5]={0,1,6,11,16};
static const int rlen[5]={1,5,5,5,5};
/* group: 0 omitted, 1 degree <=2, 2 degree <=3.  Only program selectors are classified. */
static void build_block(const F *raw,size_t real,int sparse,F out[2][32][N],uint8_t active[2][32][N]){
 memset(out,0,2*32*N*sizeof(F));memset(active,0,2*32*N);
 for(int s=0;s<4;s++){
  F in[21][16]={{0}},v[21][32]={{0}};for(size_t j=0;j<real;j++){F x[21];raw_features(raw+j*W+s*25,x);for(int k=0;k<21;k++)in[k][j]=x[k];}
  Gate g;int need[21]={0},group[5]={0};
  for(int k=0;k<5;k++){
   g.kind[k]=sparse?classify(in[goff[k]],&g.constant[k]):2;
   if(!sparse){group[k]=k>=3?2:1;continue;}
   if(g.kind[k]==0){INC(skipped,1);continue;}
   if(g.kind[k]==1&&k==0){assert(g.constant[k]==1);INC(skipped,1);continue;}
   if(g.kind[k]==1&&(k==1||k==2)){
    /* A constant nonzero selector times a degree<16 linear residual: zero iff all domain rows are zero. Charge this check. */
    for(int i=0;i<16;i++)for(int j=0;j<5;j++){F r=k==1?fsub(fadd(in[5+j][i],in[10+j][i]),in[j][i]):fsub(in[5+j][i],fadd(in[10+j][i],in[j][i]));INC(linear_checks,1);assert(!r);}
    INC(skipped,1);continue;
   }
   group[k]=(k>=3&&g.kind[k]==2)?2:1;
  }
  for(int k=0;k<5;k++)if(group[k]){
   int nc=group[k];if(g.kind[k]==2)need[goff[k]]=MAX(need[goff[k]],nc);
   if(k)for(int j=0;j<15;j++)need[j]=MAX(need[j],nc);
  }
  /* Baseline shares the inverse transform between the two cosets; it also projects is_real before FFT. */
  for(int j=0;j<21;j++)if(need[j])transform(in[j],v[j],need[j]);
  for(int i=0;i<32;i++){
   F x[21];for(int j=0;j<21;j++)x[j]=v[j][i];for(int k=0;k<5;k++)if(g.kind[k]==1)x[goff[k]]=g.constant[k];
   const F *o=x,*a=x+5,*b=x+10;
   for(int k=0;k<5;k++)if(group[k]&&i<16*group[k]){
    int gg=group[k]-1;F rr[5];F gate=x[goff[k]];
    if(k==0)rr[0]=fm(gate,fsub(gate,1));
    else if(k==1)for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(fadd(a[j],b[j]),o[j]));
    else if(k==2)for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(a[j],fadd(b[j],o[j])));
    else if(k==3){ring(a,b,rr);for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(rr[j],o[j]));}
    else {ring(b,o,rr);for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(a[j],rr[j]));}
    for(int j=0;j<rlen[k];j++){int q=s*21+rstart[k]+j;out[gg][i][q]=rr[j];active[gg][i][q]=1;INC(terms,1);}
   }
  }
 }
}
static E dot(const F *r,const uint8_t *active,const E*w,int n){E a=zero;uint64_t acc[5]={0};int k=0;for(int j=0;j<n;j++)if(!active||active[j]){for(int i=0;i<5;i++){acc[i]+=(uint64_t)r[j]*w[j].x[i];INC(wide,1);}if(++k==4){for(int i=0;i<5;i++){a.x[i]=fadd(a.x[i],wide_reduce(acc[i]));acc[i]=0;}k=0;}}if(k)for(int i=0;i<5;i++)a.x[i]=fadd(a.x[i],wide_reduce(acc[i]));return a;}
typedef struct{size_t h,nb;F *raw;E *eq;E low[16],alpha,beta,r0;} Fixture;
typedef struct{E coeff[61],claim;E *fold;size_t nb;} Result;
static Fixture fixture(size_t h,int shape,uint64_t seed){rng=seed;Fixture f={.h=h,.nb=(h+15)/16};f.raw=calloc(h*W,sizeof(F));f.eq=malloc(f.nb*sizeof(E));assert(f.raw&&f.eq);for(size_t i=0;i<h;i++)for(int s=0;s<4;s++)make_row(f.raw+i*W+s*25,shape,i,s);/* Independent factored high equality table, truncating zero virtual blocks. */
 E z[32];int d=0;while(((size_t)1<<d)<f.nb)d++;for(int i=0;i<d;i++)z[i]=randome();for(size_t i=0;i<f.nb;i++){E e=one;for(int j=0;j<d;j++)e=mul(e,(i>>j)&1?z[j]:sub(one,z[j]));f.eq[i]=e;}for(int j=0;j<4;j++)z[j]=randome();for(int i=0;i<16;i++){E e=one;for(int j=0;j<4;j++)e=mul(e,(i>>j)&1?z[j]:sub(one,z[j]));f.low[i]=e;}f.alpha=randome();f.beta=randome();f.r0=randome();return f;}
static void weights(E alpha,E *w,int n){E a=one;for(int i=n-1;i>=0;i--){w[i]=a;a=mul(a,alpha);}}
static void quotient(E a[2][32],E inner[46]){E q[2][16],c[16];for(int i=0;i<16;i++)c[i]=scale(a[0][i],ivvan[0]);ecoef(c,q[0],0);for(int j=0;j<16;j++){inner[j]=sub(inner[j],q[0][j]);inner[j+16]=add(inner[j+16],q[0][j]);}for(int k=0;k<2;k++){for(int i=0;i<16;i++)c[i]=scale(a[1][k*16+i],ivvan[k]);ecoef(c,q[k],k);}for(int i=0;i<16;i++){E high=scale(sub(q[1][i],q[0][i]),ivdiff),low=sub(q[0][i],scale(high,cs[0]));inner[i]=sub(inner[i],low);inner[i+16]=add(inner[i+16],sub(low,high));if(i<14)inner[i+32]=add(inner[i+32],high);else assert(eqe(high,zero));}}
/* Degree control, public-selector direct, joint block-axis contraction, both, identical timing control. */
static const char *names[MODES]={"DegreeWide","SelectorWide","JointDegree","JointSelector","DegreeControl"};
static void compute(const Fixture *f,int mode,Result *res,int folds){if(mode==4)mode=0;memset(res,0,sizeof(*res));res->nb=f->nb;E w[N],beta[W],a[2][32]={0},b[16]={0};weights(f->alpha,w,N);weights(f->beta,beta,W);
 /* Joint contraction keeps only a four-block tile of raw products; group reductions are charged. */
 uint64_t (*acc)[32][N][5]=NULL;E (*total)[32][N]=NULL;uint8_t (*seen)[32][N]=NULL,(*tile)[32][N]=NULL;
 if(mode>=2){acc=calloc(2,sizeof(*acc));total=calloc(2,sizeof(*total));seen=calloc(2,sizeof(*seen));tile=calloc(2,sizeof(*tile));assert(acc&&total&&seen&&tile);}
 for(size_t x=0;x<f->nb;x++){
  size_t real=f->h-16*x;if(real>16)real=16;const F *raw=f->raw+x*16*W;F r[2][32][N];uint8_t act[2][32][N];build_block(raw,real,mode&1,r,act);
  for(int j=0;j<(int)real;j++)b[j]=add(b[j],mul(dot(raw+j*W,NULL,beta,W),f->eq[x]));
  if(mode<2){for(int g=0;g<2;g++)for(int j=0;j<16*(g+1);j++){int any=0;for(int k=0;k<N;k++)any|=act[g][j][k];if(any)a[g][j]=add(a[g][j],mul(dot(r[g][j],act[g][j],w,N),f->eq[x]));}}
  else {
   for(int g=0;g<2;g++)for(int j=0;j<16*(g+1);j++)for(int k=0;k<N;k++)if(act[g][j][k]){seen[g][j][k]=tile[g][j][k]=1;for(int z=0;z<5;z++){acc[g][j][k][z]+=(uint64_t)r[g][j][k]*f->eq[x].x[z];INC(wide,1);}}
   if(x%4==3||x+1==f->nb){for(int g=0;g<2;g++)for(int j=0;j<16*(g+1);j++)for(int k=0;k<N;k++)if(tile[g][j][k])for(int z=0;z<5;z++){total[g][j][k].x[z]=fadd(total[g][j][k].x[z],wide_reduce(acc[g][j][k][z]));acc[g][j][k][z]=0;}memset(tile,0,2*sizeof(*tile));}
  }
 }
 if(mode>=2){for(int g=0;g<2;g++)for(int j=0;j<16*(g+1);j++)for(int k=0;k<N;k++)if(seen[g][j][k])a[g][j]=add(a[g][j],mul(total[g][j][k],w[k]));free(acc);free(total);free(seen);free(tile);}
 E inner[46]={0},elo[16],bc[16];quotient(a,inner);ecoef(b,bc,-1);ecoef(f->low,elo,-1);for(int i=0;i<16;i++)inner[i]=add(inner[i],bc[i]);for(int i=0;i<16;i++)for(int j=0;j<46;j++)res->coeff[i+j]=add(res->coeff[i+j],mul(elo[i],inner[j]));for(int i=0;i<61;i+=16)res->claim=add(res->claim,res->coeff[i]);res->claim=scale(res->claim,16);
 if(folds){E l[16];lage(f->r0,l);res->fold=calloc(f->nb*W,sizeof(E));assert(res->fold);for(size_t x=0;x<f->nb;x++){size_t real=f->h-16*x;if(real>16)real=16;for(int k=0;k<W;k++){F row[16]={0};for(size_t j=0;j<real;j++)row[j]=f->raw[(x*16+j)*W+k];res->fold[x*W+k]=dot(row,NULL,l,16);}}}
}
/* Independent point oracle: full 84 source assertions, raw 100-column GKR term, explicit Lagrange. */
static E oracle(const Fixture *f,F point){F l[16];for(int i=0;i<16;i++)l[i]=lagbase(point,i);E beta[W];weights(f->beta,beta,W);E sum=zero,lo=zero;for(int j=0;j<16;j++)lo=add(lo,scale(f->low[j],l[j]));for(size_t b=0;b<f->nb;b++){F row[W]={0},rr[N];size_t n=f->h-16*b;if(n>16)n=16;for(int c=0;c<W;c++)for(size_t j=0;j<n;j++)row[c]=fadd(row[c],fm(f->raw[(16*b+j)*W+c],l[j]));for(int s=0;s<4;s++){F x[21];raw_features(row+25*s,x);residual(x,rr+s*21);}E v=zero;for(int j=0;j<N;j++)v=add(mul(v,f->alpha),lift(rr[j]));for(int j=0;j<W;j++)v=add(v,scale(beta[j],row[j]));sum=add(sum,mul(f->eq[b],v));}return mul(lo,sum);}
static void release_fixture(Fixture *f){free(f->raw);free(f->eq);}
static void same(Result *a,Result*b,int folds){assert(a->nb==b->nb);assert(!memcmp(a->coeff,b->coeff,sizeof(a->coeff)));assert(eqe(a->claim,b->claim));if(folds)assert(!memcmp(a->fold,b->fold,a->nb*W*sizeof(E)));}
static void validate(void){assert((uint64_t)(P-1)*(P-1)<=UINT64_MAX/4);for(int i=0;i<256;i++){E a=randome(),b=randome(),q;if(i==0)for(int j=0;j<5;j++)a.x[j]=b.x[j]=P-1;ring_ref(a.x,b.x,q.x);assert(eqe(mul(a,b),q));}int cases=0;size_t hs[]={1,15,16,17,33,65};for(int sh=0;sh<5;sh++)for(int i=0;i<6;i++){Fixture f=fixture(hs[i],sh,100+sh*6+i);if(i==0)f.alpha=zero;if(i==1)f.alpha=one;if(i==2)f.r0=lift(root[7]);if(i==3)f.r0=zero;if(i==4)f.eq[0]=zero;Result a,b;compute(&f,0,&a,1);for(int mode=1;mode<MODES;mode++){compute(&f,mode,&b,1);same(&a,&b,1);free(b.fold);}E l[16];lage(f.r0,l);for(size_t x=0;x<f.nb;x++)for(int k=0;k<W;k++){E ex=zero;for(int j=0;j<16&&16*x+j<f.h;j++)ex=add(ex,scale(l[j],f.raw[(16*x+j)*W+k]));assert(eqe(ex,a.fold[x*W+k]));}for(size_t x=0;x<f.h;x++)for(int k=0;k<4;k++){F feat[21],r[21];raw_features(f.raw+x*W+k*25,feat);residual(feat,r);for(int j=0;j<21;j++)assert(r[j]==0);}for(F p=0;p<64;p++)assert(eqe(horner(a.coeff,61,lift(p)),oracle(&f,p)));E claim=zero;for(int j=0;j<16;j++)claim=add(claim,oracle(&f,root[j]));assert(eqe(claim,a.claim));free(a.fold);release_fixture(&f);cases++;}fprintf(stderr,"validated %d fixtures, %d alternate paths, %d direct point checks, all raw folded rows\n",cases,cases*(MODES-1),cases*80);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
int main(int argc,char **argv){plan();validate();int rep=argc>1?atoi(argv[1]):3;uint64_t seed=argc>2?strtoull(argv[2],NULL,10):123;int small=argc>3?atoi(argv[3]):0;int folds=argc>4?atoi(argv[4]):1;puts("shape,height,rep,mode,seconds,mul,add,wide,red,fft,terms,skipped,linear_checks");for(int sh=0;sh<5;sh++)for(int hi=0;hi<3;hi++){size_t h=small?33:(size_t[]){32,4093,16384}[hi];Fixture f=fixture(h,sh,seed+sh*11+hi);Result a,b;compute(&f,0,&a,folds);for(int j=0;j<rep;j++)for(int q=0;q<MODES;q++){int m=(q+j+seed%MODES)%MODES;memset(&ct,0,sizeof(ct));double t=now();compute(&f,m,&b,folds);double elapsed=now()-t;same(&a,&b,folds);printf("%d,%zu,%d,%s,%.9f,%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64"\n",sh,h,j,names[m],elapsed,ct.mul,ct.add,ct.wide,ct.red,ct.fft,ct.terms,ct.skipped,ct.linear_checks);fflush(stdout);free(b.fold);}free(a.fold);release_fixture(&f);if(small)break;}return 0;}
