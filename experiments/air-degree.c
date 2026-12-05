/* Independent full explicit AIR arithmetic for five source-anchored recursion chips.
 * Synthetic valid rows, fixed challenges; no lookup proof or runtime integration. */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#define P UINT32_C(2130706433)
#define W 100
#define K 16
#define MAXD 20
#define MODES 14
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
/* Source-logical column order, not upstream repr(C) storage order. */
enum {SELECT,BASE,EXT,EXT2FELT,MEMVAR};
enum {RAW2,RANK2,DEGREE,SPLIT,HIGH_PRODUCT,CONTROL,KARATSUBA,DIAGONAL,TOOM,DEGREE_QUAD,HIGH_QUAD,KARA_GROUP,DIAG_GROUP,WIDE_GROUP};
#define NC 84
static int width(int k){return (int[]){13,52,100,17,14}[k];}
static int nconstraints(int k){return (int[]){2,20,84,0,0}[k];}
static int fwidth(int k){return (int[]){4,32,80,0,0}[k];}
static const char *names[]={"Select","BaseAlu","ExtAlu","Ext2Felt","MemoryVar"};
static const char *mnames[]={"Raw2","Rank2","Degree","SplitSelect","HighProduct","Control","Karatsuba","Diagonal","Toom9","DegreeQuad","HighQuad","KaraGrouped","DiagGrouped","WideDiagGrouped"};
static void cosets(F in[16],F out[32],int count){ntt(in,ri);for(int c=0;c<count;c++){F y[16];for(int j=0;j<16;j++)y[j]=mulf(in[j],tw[c][j]);ntt(y,root);memcpy(out+16*c,y,sizeof(y));}}
static void project_f(int k,const F *t,F *o){if(k==SELECT){o[0]=t[0];o[1]=subf(t[2],t[1]);o[2]=subf(t[3],t[1]);o[3]=subf(t[4],t[2]);return;}if(k>EXT)return;int d=k==BASE?1:5;for(int s=0;s<4;s++){int j=s*(3*d+5),p=12*d+10*s+3;memcpy(o+j,t+s*3*d,3*d*sizeof(F));memcpy(o+j+3*d,t+p,4*sizeof(F));o[j+3*d+4]=addf(t[p+4],t[p+5]);}}
static void project_e(int k,const E *t,E *o){if(k==SELECT){o[0]=t[0];o[1]=sub(t[2],t[1]);o[2]=sub(t[3],t[1]);o[3]=sub(t[4],t[2]);return;}if(k>EXT)return;int d=k==BASE?1:5;for(int s=0;s<4;s++){int j=s*(3*d+5),p=12*d+10*s+3;memcpy(o+j,t+s*3*d,3*d*sizeof(E));memcpy(o+j+3*d,t+p,4*sizeof(E));o[j+3*d+4]=add(t[p+4],t[p+5]);}}
/* Five-coordinate polynomial multiplication for the nested recursion extension. */
static void ring_f(int d,const F *a,const F *b,F *o){F t[9]={0};if(d==1){o[0]=mulf(a[0],b[0]);return;}for(int i=0;i<5;i++)for(int j=0;j<5;j++)t[i+j]=addf(t[i+j],mulf(a[i],b[j]));for(int i=8;i>=5;i--){t[i-5]=addf(t[i-5],t[i]);t[i-3]=subf(t[i-3],t[i]);}memcpy(o,t,5*sizeof(F));}
static void ring_e(int d,const E *a,const E *b,E *o){E t[9]={0};if(d==1){o[0]=mul(a[0],b[0]);return;}for(int i=0;i<5;i++)for(int j=0;j<5;j++)t[i+j]=add(t[i+j],mul(a[i],b[j]));for(int i=8;i>=5;i--){t[i-5]=add(t[i-5],t[i]);t[i-3]=sub(t[i-3],t[i]);}memcpy(o,t,5*sizeof(E));}
/* Rank-15 exact polynomial product: 3+2 split, three-term products use
 * three diagonal and three polarization products. No division or padding. */
static void product3(const E *a,const E *b,E *o){E d0=mul(a[0],b[0]),d1=mul(a[1],b[1]),d2=mul(a[2],b[2]);E p01=sub(sub(mul(add(a[0],a[1]),add(b[0],b[1])),d0),d1),p02=sub(sub(mul(add(a[0],a[2]),add(b[0],b[2])),d0),d2),p12=sub(sub(mul(add(a[1],a[2]),add(b[1],b[2])),d1),d2);o[0]=d0;o[1]=p01;o[2]=add(d1,p02);o[3]=p12;o[4]=d2;}
static void ring_kara(const E *a,const E *b,E *o){E l[5],h[5]={0},m[5],sa[3]={add(a[0],a[3]),add(a[1],a[4]),a[2]},sb[3]={add(b[0],b[3]),add(b[1],b[4]),b[2]};product3(a,b,l);h[0]=mul(a[3],b[3]);h[2]=mul(a[4],b[4]);h[1]=sub(sub(mul(add(a[3],a[4]),add(b[3],b[4])),h[0]),h[2]);product3(sa,sb,m);E t[9]={0};for(int i=0;i<5;i++){t[i]=add(t[i],l[i]);t[i+3]=add(t[i+3],sub(sub(m[i],l[i]),h[i]));if(i<3)t[i+6]=add(t[i+6],h[i]);}for(int i=8;i>=5;i--){t[i-5]=add(t[i-5],t[i]);t[i-3]=sub(t[i-3],t[i]);}memcpy(o,t,5*sizeof(E));}
/* The nested algebra E[Y]/(Y^5+Y^2-1) splits at all Frobenius conjugates
 * of the outer field generator. V is constant, V^{-1} recovers raw columns. */
static E V[5][5],Vi[5][5];
static void matvec(E m[5][5],const E *a,E *out){E v[5];for(int i=0;i<5;i++){v[i]=Z;for(int j=0;j<5;j++){if(equal(m[i][j],O))v[i]=add(v[i],a[j]);else if(!zero(m[i][j]))v[i]=add(v[i],mul(m[i][j],a[j]));}}memcpy(out,v,sizeof(v));}
static void diag_plan(void){E r={{0,1,0,0,0}},start=r,aug[5][10];for(int i=0;i<5;i++){assert(zero(sub(add(powe(r,5),powe(r,2)),O)));V[i][0]=O;for(int j=1;j<5;j++)V[i][j]=mul(V[i][j-1],r);for(int j=0;j<i;j++)assert(!equal(V[j][1],r));r=powe(r,P);}assert(equal(r,start));for(int i=0;i<5;i++)for(int j=0;j<10;j++)aug[i][j]=j<5?V[i][j]:lift(i==j-5);for(int j=0;j<5;j++){int q=j;while(q<5&&zero(aug[q][j]))q++;assert(q<5);for(int k=0;k<10;k++){E t=aug[j][k];aug[j][k]=aug[q][k];aug[q][k]=t;}E inv=inve(aug[j][j]);for(int k=0;k<10;k++)aug[j][k]=mul(aug[j][k],inv);for(int i=0;i<5;i++)if(i!=j){E f=aug[i][j];for(int k=0;k<10;k++)aug[i][k]=sub(aug[i][k],mul(f,aug[j][k]));}}for(int i=0;i<5;i++)for(int j=0;j<5;j++){assert(equal(aug[i][j],lift(i==j)));Vi[i][j]=aug[i][j+5];}for(int i=0;i<5;i++)for(int j=0;j<5;j++){E e=Z;for(int k=0;k<5;k++)e=add(e,mul(V[i][k],Vi[k][j]));assert(equal(e,lift(i==j)));}}
static void diag_row(E *t,int inverse){for(int s=0;s<12;s++)matvec(inverse?Vi:V,t+5*s,t+5*s);}
/* Flatten the fixed E-linear Vandermonde map over the base field.
 * Sparse constant supports are public. Four products fit in uint64_t. */
typedef struct{int n;uint8_t pos[25];F coef[25];} LinearRow;
static LinearRow VM[2][25];
static void wide_plan(void){for(int inv=0;inv<2;inv++)for(int col=0;col<25;col++){E a[5]={0},o[5];a[col/5].x[col%5]=1;matvec(inv?Vi:V,a,o);for(int r=0;r<25;r++){F v=o[r/5].x[r%5];if(v){LinearRow *row=&VM[inv][r];row->pos[row->n]=col;row->coef[row->n++]=v;}}}}
static void wide_matvec(const E *a,E *o,int inv){F in[25],out[25];memcpy(in,a,sizeof(in));for(int i=0;i<25;i++){const LinearRow *row=&VM[inv][i];F sum=0;for(int j=0;j<row->n;){int end=j+4<row->n?j+4:row->n;uint64_t raw=0;for(;j<end;j++){I(wide_products);raw+=(uint64_t)in[row->pos[j]]*row->coef[j];}I(wide_reductions);sum=addf(sum,(F)(raw%P));}out[i]=sum;}memcpy(o,out,sizeof(out));}
static int is_diag(int mode){return mode==DIAGONAL||mode==DIAG_GROUP||mode==WIDE_GROUP;}
static void diag_mode_row(E *t,int inverse,int mode){if(mode==WIDE_GROUP){for(int s=0;s<12;s++)wide_matvec(t+5*s,t+5*s,inverse);}else diag_row(t,inverse);}
static void dual_weights(const E *a,E *b){for(int s=0;s<4;s++){int off=s*21;b[off]=a[off];for(int g=0;g<4;g++)for(int i=0;i<5;i++){E z=Z;for(int j=0;j<5;j++)z=add(z,mul(a[off+1+5*g+j],Vi[j][i]));b[off+1+5*g+i]=z;}}}
/* Strong direct evaluation/interpolation control: product of degree<=4
 * polynomials at 0,+/-1,+/-2,+/-3,+/-4. Interpolate already reduced modulo f. */
static F TM[5][9];
static void toom_plan(void){F nodes[9]={0,1,P-1,2,P-2,3,P-3,4,P-4};for(int j=0;j<9;j++){F a[9]={1},den=1;int len=1;for(int k=0;k<9;k++)if(k!=j){F b[9]={0};for(int t=0;t<len;t++){b[t]=subf(b[t],mulf(a[t],nodes[k]));b[t+1]=addf(b[t+1],a[t]);}memcpy(a,b,sizeof(a));len++;den=mulf(den,subf(nodes[j],nodes[k]));}for(int k=8;k>=5;k--){a[k-5]=addf(a[k-5],a[k]);a[k-3]=subf(a[k-3],a[k]);}F inv=invf(den);for(int k=0;k<5;k++)TM[k][j]=mulf(a[k],inv);}}
static void eval_pair(const E *a,F x,E *plus,E *minus){E ev,od;if(x==1){ev=add(add(a[0],a[2]),a[4]);od=add(a[1],a[3]);}else {F x2=x*x,x3=x2*x,x4=x3*x;ev=add(a[0],add(scale(a[2],x2),scale(a[4],x4)));od=add(scale(a[1],x),scale(a[3],x3));}*plus=add(ev,od);*minus=sub(ev,od);}
static void ring_toom(const E *a,const E *b,E *o){E v[9];v[0]=mul(a[0],b[0]);for(F x=1;x<=4;x++){E ap,am,bp,bm;eval_pair(a,x,&ap,&am);eval_pair(b,x,&bp,&bm);v[2*x-1]=mul(ap,bp);v[2*x]=mul(am,bm);}for(int i=0;i<5;i++){E c=Z;for(int j=0;j<9;j++){if(TM[i][j]==1)c=add(c,v[j]);else if(TM[i][j])c=add(c,scale(v[j],TM[i][j]));}o[i]=c;}}
static void ring_mode(int d,const E *a,const E *b,E *o,int mode){if(d==5&&is_diag(mode)){for(int i=0;i<5;i++)o[i]=mul(a[i],b[i]);}else if(d==5&&(mode==KARATSUBA||mode==KARA_GROUP))ring_kara(a,b,o);else if(d==5&&mode==TOOM)ring_toom(a,b,o);else ring_e(d,a,b,o);}
static void check_ring(void){rngstate=0x218299;for(int n=0;n<256;n++){E a[5],b[5],o[5],p[5],va[5],vb[5],v[5];for(int j=0;j<5;j++){a[j]=n<25?lift(n/5==j):n==25?(E){{P-1,P-1,P-1,P-1,P-1}}:rnde();b[j]=n<25?lift(n%5==j):n==25?(E){{P-1,P-1,P-1,P-1,P-1}}:rnde();}ring_e(5,a,b,o);ring_kara(a,b,p);assert(!memcmp(o,p,sizeof(o)));ring_toom(a,b,p);assert(!memcmp(o,p,sizeof(o)));matvec(V,a,va);matvec(V,b,vb);for(int j=0;j<5;j++)v[j]=mul(va[j],vb[j]);matvec(Vi,v,p);assert(!memcmp(o,p,sizeof(o)));matvec(Vi,va,p);assert(!memcmp(a,p,sizeof(a)));wide_matvec(a,p,0);assert(!memcmp(p,va,sizeof(p)));wide_matvec(p,p,1);assert(!memcmp(a,p,sizeof(a)));}}
/* Quadratic assertions: bool, add, sub. Cubic assertions: mul, div.
 * Coefficients are powers of the unchanged Horner challenge, in source order. */
static void constraint_f(int k,const F *t,const E *w,int groups,E *q,E *c){*q=*c=Z;if(k==SELECT){if(groups&1){F n=mulf(t[0],t[1]);*q=add(scale(w[0],subf(t[2],n)),scale(w[1],addf(t[3],n)));}return;}if(k>EXT)return;int d=k==BASE?1:5;for(int s=0;s<4;s++){const F *o=t+s*(3*d+5),*a=o+d,*b=a+d,*g=b+d;const E *v=w+s*(1+4*d);if(groups&1){F r=addf(addf(g[0],g[1]),addf(g[2],g[3]));*q=add(*q,scale(v[0],mulf(r,subf(r,1))));for(int j=0;j<d;j++){*q=add(*q,scale(v[1+j],mulf(g[0],subf(addf(a[j],b[j]),o[j]))));*q=add(*q,scale(v[1+d+j],mulf(g[1],subf(a[j],addf(b[j],o[j])))));}}if(groups&2){F ab[5],bo[5];ring_f(d,a,b,ab);ring_f(d,b,o,bo);for(int j=0;j<d;j++){*c=add(*c,scale(v[1+2*d+j],mulf(g[2],subf(o[j],ab[j]))));*c=add(*c,scale(v[1+3*d+j],mulf(g[4],k==BASE?subf(bo[j],a[j]):subf(a[j],bo[j]))));}}}}
static E constraint_e(int k,const E *t,const E *w,int mode){if(k==SELECT){E n=mul(t[0],t[1]);return add(mul(w[0],sub(t[2],n)),mul(w[1],add(t[3],n)));}if(k>EXT)return Z;E sum=Z;int d=k==BASE?1:5;for(int s=0;s<4;s++){const E *o=t+s*(3*d+5),*a=o+d,*b=a+d,*g=b+d,*v=w+s*(1+4*d);E r=add(add(g[0],g[1]),add(g[2],g[3])),ab[5],bo[5];sum=add(sum,mul(v[0],mul(r,sub(r,O))));ring_mode(d,a,b,ab,mode);ring_mode(d,b,o,bo,mode);for(int j=0;j<d;j++){sum=add(sum,mul(v[1+j],mul(g[0],sub(add(a[j],b[j]),o[j]))));sum=add(sum,mul(v[1+d+j],mul(g[1],sub(a[j],add(b[j],o[j])))));sum=add(sum,mul(v[1+2*d+j],mul(g[2],sub(o[j],ab[j]))));sum=add(sum,mul(v[1+3*d+j],mul(g[4],k==BASE?sub(bo[j],a[j]):sub(a[j],bo[j]))));}}return sum;}
/* A stronger direct control: factor each gate outside the RLC of the
 * five coefficient assertions. Identical grouping in all three modes. */
static E constraint_grouped(const E *t,const E *w,int mode){E sum=Z;for(int s=0;s<4;s++){const E *o=t+20*s,*a=o+5,*b=a+5,*g=b+5,*v=w+21*s;E r=add(add(g[0],g[1]),add(g[2],g[3])),ab[5],bo[5],sa=Z,ss=Z,sm=Z,sd=Z;sum=add(sum,mul(v[0],mul(r,sub(r,O))));ring_mode(5,a,b,ab,mode);ring_mode(5,b,o,bo,mode);for(int j=0;j<5;j++){sa=add(sa,mul(v[1+j],sub(add(a[j],b[j]),o[j])));ss=add(ss,mul(v[6+j],sub(a[j],add(b[j],o[j]))));sm=add(sm,mul(v[11+j],sub(o[j],ab[j])));sd=add(sd,mul(v[16+j],sub(a[j],bo[j])));}sum=add(sum,add(add(mul(g[0],sa),mul(g[1],ss)),add(mul(g[2],sm),mul(g[4],sd))));}return sum;}
/* Independent source expression order, without projected inputs or weighted groups. */
static E source_eval(int k,const E *t,E alpha){if(k==SELECT){E b=t[0],a=t[1],c=t[2];E c1=sub(t[3],add(mul(b,c),mul(sub(O,b),a))),c2=sub(t[4],add(mul(b,a),mul(sub(O,b),c)));return add(mul(c1,alpha),c2);}if(k>EXT)return Z;E out=Z;int d=k==BASE?1:5;for(int s=0;s<4;s++){const E *o=t+s*3*d,*a=o+d,*b=a+d,*g=t+12*d+s*10+3;E r=add(add(g[0],g[1]),add(g[2],g[3])),ab[5],bo[5];out=add(mul(out,alpha),mul(r,sub(r,O)));ring_e(d,a,b,ab);ring_e(d,b,o,bo);for(int j=0;j<d;j++)out=add(mul(out,alpha),mul(g[0],sub(add(a[j],b[j]),o[j])));for(int j=0;j<d;j++)out=add(mul(out,alpha),mul(g[1],sub(a[j],add(b[j],o[j]))));for(int j=0;j<d;j++)out=add(mul(out,alpha),mul(g[2],sub(o[j],ab[j])));for(int j=0;j<d;j++)out=add(mul(out,alpha),mul(add(g[4],g[5]),k==BASE?sub(bo[j],a[j]):sub(a[j],bo[j])));}return out;}
static int needs_second(int k,int col){if(k==SELECT||k>EXT)return 0;int d=k==BASE?1:5;int c=col%(3*d+5);return c<3*d||c==3*d+2||c==3*d+4;}
static void add_quotient(E *inner,const E q[16],int n){for(int j=0;j<n;j++){inner[j]=sub(inner[j],q[j]);inner[j+16]=add(inner[j+16],q[j]);}}
static void one_quotient(const E av[16],E q[16]){E v[16];for(int j=0;j<16;j++)v[j]=scale(av[j],qinv[0]);transform_e16(v,q,0);assert(zero(q[15]));}
/* Sum of all high-product coefficients, no low outputs materialized. Inverse
 * DFTs are unnormalized; apply inv16^2 once to aggregated quotient. */
static F high_coeff(const F *a,const F *b,int k){F sum=0;for(int i=k-15;i<16;){uint64_t raw=0;int end=i+4<16?i+4:16;for(;i<end;i++){I(wide_products);raw+=(uint64_t)a[i]*b[k-i];}I(wide_reductions);sum=addf(sum,(F)(raw%P));}return sum;}
typedef struct {size_t h;int d,k,w;F *t;E z[MAXD],r[MAXD],beta[W],alpha,coeff[NC],r0;} Fixture;
typedef struct {E skip[61];E round[MAXD][5];E opening[W],claim,closing;int n;} Result;
static Fixture fixture(int k,size_t h,int d,int edge,uint64_t seed){Fixture f={.h=h,.d=d,.k=k,.w=width(k)};assert(h>0&&h<=((size_t)1<<d)&&d>4&&d<=MAXD);rngstate=seed?seed:1;f.t=mem(h*f.w,sizeof(F));for(size_t i=0;i<h;i++){F *t=f.t+i*f.w;for(int j=0;j<f.w;j++)t[j]=rnd();if(k==SELECT){F b=rnd()&1;t[0]=b;t[3]=b?t[2]:t[1];t[4]=b?t[1]:t[2];}else if(k<=EXT){int d=k==BASE?1:5;for(int s=0;s<4;s++){F *o=t+s*3*d,*a=o+d,*b=a+d,*g=t+12*d+s*10+3;int op=rnd()%4;for(int j=0;j<6;j++)g[j]=0;g[op]=1;if(op==0)for(int j=0;j<d;j++)o[j]=addf(a[j],b[j]);else if(op==1)for(int j=0;j<d;j++)o[j]=subf(a[j],b[j]);else if(op==2)ring_f(d,a,b,o);else {g[4+(rnd()&1)]=1;ring_f(d,b,o,a);}}}}
for(int j=0;j<d;j++){f.z[j]=rnde();f.r[j]=rnde();}for(int j=0;j<f.w;j++)f.beta[j]=rnde();f.alpha=rnde();int nc=nconstraints(k);E power=O;for(int j=nc-1;j>=0;j--){f.coeff[j]=power;power=mul(power,f.alpha);}f.r0=rnde();if(edge==1){f.r0=lift(root[7]);f.z[4]=Z;f.r[4]=O;}if(edge==2){f.r0=Z;f.z[4]=O;f.r[4]=Z;}if(edge==3){f.z[0]=O;f.r0=lift(root[0]);f.z[5]=Z;f.r[5]=O;}if(edge==4){f.alpha=Z;for(int j=0;j<nc;j++)f.coeff[j]=j==nc-1?O:Z;f.z[4]=lift(invf(2));}return f;}
static E bval(const F *v,const E *beta,int w){E s=Z;for(int j=0;j<w;j++)s=add(s,scale(beta[j],v[j]));return s;}
static E beval(const E *v,const E *beta,int w){E s=Z;for(int j=0;j<w;j++)s=add(s,mul(beta[j],v[j]));return s;}
static void check_source(const Fixture *f){int k=f->k,w=f->w,fw=fwidth(k);for(int j=0;j<16;j++){F t[W],q[W];E u[W],v[W],a,b;for(int i=0;i<w;i++){t[i]=j==0?0:j==1?P-1:rnd();u[i]=lift(t[i]);v[i]=j==0?Z:j==1?(E){{P-1,P-1,P-1,P-1,P-1}}:rnde();}project_f(k,t,q);constraint_f(k,q,f->coeff,3,&a,&b);assert(equal(add(a,b),source_eval(k,u,f->alpha)));E x[W];project_e(k,v,x);assert(equal(constraint_e(k,x,f->coeff,RAW2),source_eval(k,v,f->alpha)));if(k==EXT){E dw[NC];dual_weights(f->coeff,dw);assert(equal(constraint_e(k,x,f->coeff,KARATSUBA),source_eval(k,v,f->alpha)));E expected=source_eval(k,v,f->alpha);diag_row(v,0);project_e(k,v,x);assert(equal(constraint_e(k,x,dw,DIAGONAL),expected));}if(fw)assert(fw<=w);}for(size_t i=0;i<f->h&&i<32;i++){E u[W];for(int j=0;j<w;j++)u[j]=lift(f->t[i*w+j]);assert(zero(source_eval(k,u,f->alpha)));}}
#ifdef PROFILE
static double now(void);static double phase[3],phase_start;
#define PHASE_INIT() (phase_start=now())
#define PHASE(i) do {double t_=now();phase[i]=t_-phase_start;phase_start=t_;}while(0)
#else
#define PHASE_INIT() ((void)0)
#define PHASE(i) ((void)0)
#endif
static void compute(const Fixture *f,int mode,Result *res){PHASE_INIT();memset(res,0,sizeof(*res));int quad=mode==DEGREE_QUAD||mode==HIGH_QUAD;if(mode==DEGREE_QUAD)mode=DEGREE;else if(mode==HIGH_QUAD)mode=HIGH_PRODUCT;else if(mode==CONTROL)mode=DEGREE;int k=f->k,w=f->w,fw=fwidth(k),dim=f->d-4;size_t nb=(f->h+15)/16;res->n=dim;E weights[NC],dw[NC];E wp=O;for(int j=nconstraints(k)-1;j>=0;j--){weights[j]=wp;wp=mul(wp,f->alpha);}
 E *eq=eq_prefix(f->z+4,dim,nb);E gv[16]={0},av[32]={0},aq[16]={0},dn[16]={0},qp[16]={0},inner[46]={0},eqlo[16],eqcoef[16],lag[16];
 for(size_t x=0;x<nb;x++){size_t base=x*16,rr=minz(16,f->h-base);F proj[16][W];for(size_t b=0;b<rr;b++){const F *row=f->t+(base+b)*w;gv[b]=add(gv[b],mul(bval(row,f->beta,w),eq[x]));if(mode!=RAW2&&fw)project_f(k,row,proj[b]);}
 if(mode!=RAW2&&!fw)continue;
 if(mode==HIGH_PRODUCT&&k==SELECT){F a[16]={0},b[16]={0};for(size_t i=0;i<rr;i++){a[i]=proj[i][0];b[i]=proj[i][1];}ntt(a,ri);ntt(b,ri);for(int j=0;j<15;j++)qp[j]=add(qp[j],scale(eq[x],high_coeff(a,b,j+16)));continue;}
 int split=mode==SPLIT&&k==SELECT,degree=mode>=DEGREE, sw=mode==RAW2?w:split?2:fw;F values[32][W];memset(values,0,sizeof(values));
 for(int col=0;col<sw;col++){F in[16]={0},out[32]={0};for(size_t b=0;b<rr;b++)in[b]=mode==RAW2?f->t[(base+b)*w+col]:proj[b][col];int count=degree?(needs_second(k,col)?2:1):2;cosets(in,out,count);for(int j=0;j<count*16;j++)values[j][col]=out[j];}
 if(split){for(size_t b=0;b<rr;b++)dn[b]=add(dn[b],scale(eq[x],mulf(proj[b][0],proj[b][1])));for(int j=0;j<16;j++)aq[j]=add(aq[j],scale(eq[x],mulf(values[j][0],values[j][1])));continue;}
 int samples=degree&&k==SELECT?16:32;for(int j=0;j<samples;j++){F feat[W];const F *v=values[j];if(mode==RAW2){project_f(k,v,feat);v=feat;}E q,c;constraint_f(k,v,weights,degree&&j>=16?2:3,&q,&c);if(degree){if(j<16)aq[j]=add(aq[j],mul(q,eq[x]));if(k==BASE||k==EXT)av[j]=add(av[j],mul(c,eq[x]));}else av[j]=add(av[j],mul(add(q,c),eq[x]));}}
 if(mode==HIGH_PRODUCT&&k==SELECT){E weight=sub(weights[1],weights[0]);F norm=mulf(inv16,inv16);for(int j=0;j<15;j++)qp[j]=mul(scale(qp[j],norm),weight);add_quotient(inner,qp,15);E g[16];transform_e16(gv,g,-1);for(int j=0;j<16;j++)inner[j]=add(inner[j],g[j]);}
 else if(mode==SPLIT&&k==SELECT){E c[16],q[16],g[16],weight=sub(weights[1],weights[0]);transform_e16(dn,c,-1);for(int j=0;j<16;j++)aq[j]=sub(aq[j],horner(c,16,lift(pts[j])));one_quotient(aq,q);for(int j=0;j<15;j++)q[j]=mul(q[j],weight);add_quotient(inner,q,15);transform_e16(gv,g,-1);for(int j=0;j<16;j++)inner[j]=add(inner[j],g[j]);}
 else if(mode>=DEGREE){if(k==BASE||k==EXT)recover_inner(av,gv,inner);else {E g[16];transform_e16(gv,g,-1);for(int j=0;j<16;j++)inner[j]=g[j];}if(fw){E q[16];one_quotient(aq,q);add_quotient(inner,q,15);}}
 else if(mode==RAW2||fw)recover_inner(av,gv,inner);else {E g[16];transform_e16(gv,g,-1);for(int j=0;j<16;j++)inner[j]=g[j];}
 free(eq);for(int j=0;j<16;j++)eqlo[j]=weight_at(f->z,4,j);transform_e16(eqlo,eqcoef,-1);for(int i=0;i<16;i++)for(int j=0;j<46;j++)res->skip[i+j]=add(res->skip[i+j],mul(eqcoef[i],inner[j]));
 E norm=horner(inner,46,f->r0),pref=horner(eqcoef,16,f->r0);for(int j=0;j<61;j+=16)res->claim=add(res->claim,res->skip[j]);res->claim=scale(res->claim,16);lag_e(f->r0,lag);PHASE(0);
 /* All modes retain original raw columns and the same strong suffix. */
 size_t real=nb;E *t=mem(real*w,sizeof(E)),*bs=mem(real,sizeof(E));for(size_t x=0;x<nb;x++){size_t base=x*16,rr=minz(16,f->h-base);for(size_t b=0;b<rr;b++)for(int j=0;j<w;j++)t[x*w+j]=add(t[x*w+j],scale(lag[b],f->t[(base+b)*w+j]));bs[x]=beval(t+x*w,f->beta,w);if(quad){E *row=t+x*w;bs[x]=add(bs[x],add(mul(weights[0],sub(row[3],row[1])),mul(weights[1],sub(row[4],row[2]))));}if(is_diag(mode))diag_mode_row(t+x*w,0,mode);}if(is_diag(mode))dual_weights(weights,dw);PHASE(1);
 for(int j=0;j<dim;j++){E z=f->z[j+4],r=f->r[j+4];size_t pairs=(real+1)/2;E *eqs=eq_prefix(f->z+5+j,dim-j-1,pairs);E h[4]={0};if(!fw){for(size_t i=0;i<pairs;i++){E a=bs[2*i],b=2*i+1<real?bs[2*i+1]:Z;h[0]=add(h[0],mul(eqs[i],a));h[1]=add(h[1],mul(eqs[i],sub(b,a)));}}
 else if(quad){/* Degree-two normalized response. Keep linear opening +
 * affine part in bs, and extract the leading coefficient from slopes. */
 E kweight=sub(weights[1],weights[0]),a0=Z,a1=Z,a2=Z,b0=Z,b1=Z;int small=pairs<=8,need0=small||!zero(z),need1=small||zero(z);for(size_t i=0;i<pairs;i++){size_t lo=2*i,hi=lo+1;const E *row=t+lo*w;E b=row[0],d=sub(row[2],row[1]),bh=hi<real?t[hi*w]:Z,dh=hi<real?sub(t[hi*w+2],t[hi*w+1]):Z;E db=sub(bh,b),dd=sub(dh,d);a2=add(a2,mul(eqs[i],mul(db,dd)));if(need0){a0=add(a0,mul(eqs[i],mul(b,d)));b0=add(b0,mul(eqs[i],bs[lo]));}if(need1){a1=add(a1,mul(eqs[i],mul(bh,dh)));b1=add(b1,mul(eqs[i],hi<real?bs[hi]:Z));}}
 E p0=need0?add(b0,mul(kweight,a0)):norm,p1=need1?add(b1,mul(kweight,a1)):mul(sub(norm,mul(sub(O,z),p0)),inve(z));h[0]=p0;h[2]=mul(kweight,a2);h[1]=sub(sub(p1,p0),h[2]);}
 else {E v[4]={0};const F xs[4]={0,1,2,4};int missing=pairs<=8?-1:zero(z)?0:1;for(size_t i=0;i<pairs;i++){size_t lo=2*i,hi=lo+1;E low[W],slope[W],fl[W],fd[W];for(int c=0;c<w;c++){low[c]=t[lo*w+c];slope[c]=sub(hi<real?t[hi*w+c]:Z,low[c]);}project_e(k,low,fl);project_e(k,slope,fd);E bl=bs[lo],bd=sub(hi<real?bs[hi]:Z,bl);for(int a=0;a<4;a++)if(a!=missing){F x=xs[a];E row[W];for(int c=0;c<fw;c++)row[c]=x?add(fl[c],scale(fd[c],x)):fl[c];E cv=mode>=KARA_GROUP?constraint_grouped(row,is_diag(mode)?dw:weights,mode):constraint_e(k,row,is_diag(mode)?dw:weights,mode),bv=x?add(bl,scale(bd,x)):bl;v[a]=add(v[a],mul(eqs[i],add(cv,bv)));}}if(missing==0)v[0]=norm;else if(missing==1)v[1]=mul(sub(norm,mul(sub(O,z),v[0])),inve(z));poly4(v,h);}
 weighted_poly(h,pref,z,res->round[j]);assert(equal(add(res->round[j][0],horner(res->round[j],5,O)),mul(pref,norm)));norm=horner(h,4,r);pref=mul(pref,eqbit(z,r));for(size_t i=0;i<pairs;i++){size_t lo=2*i,hi=lo+1;for(int c=0;c<w;c++)t[i*w+c]=lin(t[lo*w+c],hi<real?t[hi*w+c]:Z,r);bs[i]=lin(bs[lo],hi<real?bs[hi]:Z,r);}real=pairs;free(eqs);}
 res->closing=mul(pref,norm);if(is_diag(mode))diag_mode_row(t,1,mode);memcpy(res->opening,t,w*sizeof(E));free(t);free(bs);PHASE(2);}
/* Oracle: direct Lagrange evaluation at 64 base points, full cube suffix with
 * original-column formulas and original Horner order, including padding. */
static void oracle(const Fixture *f,const Result *res){int k=f->k,w=f->w,dim=f->d-4;size_t nb=(f->h+15)/16;E claim=Z;for(size_t i=0;i<f->h;i++)claim=add(claim,mul(weight_at(f->z,f->d,i),bval(f->t+i*w,f->beta,w)));assert(equal(claim,res->claim));
 for(F x=0;x<64;x++){F L[16];lag_basis(x,L);E e=Z,s=Z;for(int b=0;b<16;b++)e=add(e,scale(weight_at(f->z,4,b),L[b]));for(size_t q=0;q<nb;q++){size_t rr=minz(16,f->h-q*16);E row[W]={0};for(int c=0;c<w;c++){F v=0;for(size_t b=0;b<rr;b++)v=addf(v,mulf(L[b],f->t[(q*16+b)*w+c]));row[c]=lift(v);}E h=add(source_eval(k,row,f->alpha),beval(row,f->beta,w));s=add(s,mul(weight_at(f->z+4,dim,q),h));}assert(equal(horner(res->skip,61,lift(x)),mul(e,s)));}
 E lag[16];lag_e(f->r0,lag);size_t nr=(size_t)1<<dim;E *t=mem(nr*w,sizeof(E));for(size_t i=0;i<nr;i++)for(int b=0;b<16;b++){size_t row=i*16+b;if(row<f->h)for(int c=0;c<w;c++)t[i*w+c]=add(t[i*w+c],scale(lag[b],f->t[row*w+c]));}E pref=Z;for(int b=0;b<16;b++)pref=add(pref,mul(weight_at(f->z,4,b),lag[b]));
 for(int j=0;j<dim;j++){for(F x=0;x<=4;x++){E s=Z;for(size_t i=0;i<nr/2;i++){E row[W];for(int c=0;c<w;c++)row[c]=lin(t[2*i*w+c],t[(2*i+1)*w+c],lift(x));E h=add(source_eval(k,row,f->alpha),beval(row,f->beta,w));s=add(s,mul(weight_at(f->z+5+j,dim-j-1,i),h));}assert(equal(horner(res->round[j],5,lift(x)),mul(mul(pref,eqbit(f->z[j+4],lift(x))),s)));}E r=f->r[j+4];for(size_t i=0;i<nr/2;i++)for(int c=0;c<w;c++)t[i*w+c]=lin(t[2*i*w+c],t[(2*i+1)*w+c],r);nr/=2;pref=mul(pref,eqbit(f->z[j+4],r));}
 for(int j=0;j<w;j++){assert(equal(t[j],res->opening[j]));}assert(equal(res->closing,mul(pref,add(source_eval(k,t,f->alpha),beval(t,f->beta,w)))));free(t);}
static int same(const Result *a,const Result *b){return !memcmp(a,b,sizeof(*a));}
static int allowed(int k,int m){return (k==SELECT&&(m<6||m==DEGREE_QUAD||m==HIGH_QUAD))||m==RAW2||m==RANK2||m==DEGREE||m==CONTROL||(k==EXT&&(m==KARATSUBA||m==DIAGONAL||m==TOOM||m>=KARA_GROUP));}
static void check(void){size_t h[]={1,15,16,17,31,33,65};int cases=0,comp=0;for(int k=0;k<5;k++)for(int j=0;j<7;j++)for(int e=0;e<5;e++){Fixture f=fixture(k,h[j],7,e,321+101*k+17*j+3*e);check_source(&f);Result ref,r;compute(&f,RAW2,&ref);oracle(&f,&ref);for(int m=1;m<MODES;m++)if(allowed(k,m)){compute(&f,m,&r);assert(same(&r,&ref));comp++;}free(f.t);cases++;}fprintf(stderr,"verified %d whole chip cases with source-form oracle, %d complete alternate paths, %d source-form field comparisons\n",cases,comp,cases*32);}
static double now(void){struct timespec t;assert(!clock_gettime(CLOCK_MONOTONIC,&t));return t.tv_sec+t.tv_nsec*1e-9;}
static volatile F sink;
int main(int argc,char **argv){plan();diag_plan();toom_plan();wide_plan();check_ring();check();int repeats=argc>1?atoi(argv[1]):3;uint64_t seed=argc>2?strtoull(argv[2],NULL,10):1;int small=argc>3?atoi(argv[3]):0;if(repeats<=0)return 0;size_t hs[]={32,4093,16384};int ds[]={18,14,14};puts("chip,height,dim,round,mode,seconds,fm,fa,sm,ea,em,wide_products,wide_reductions");for(int k=0;k<5;k++)for(int i=0;i<3;i++){size_t h=small?33:hs[i];int d=small?8:ds[i];Fixture f=fixture(k,h,d,0,seed+100*k+i);Result ref,r;compute(&f,RANK2,&ref);for(int j=0;j<repeats;j++)for(int q=0;q<MODES;q++){int m=(q+j+seed%MODES)%MODES;if(!allowed(k,m))continue;memset(&ct,0,sizeof(ct));double start=now();compute(&f,m,&r);double elapsed=now()-start;assert(same(&r,&ref));sink^=r.opening[0].x[0];
#ifdef PROFILE
fprintf(stderr,"profile,%s,%zu,%d,%s,%.9f,%.9f,%.9f\n",names[k],h,j,mnames[m],phase[0],phase[1],phase[2]);
#endif
printf("%s,%zu,%d,%d,%s,%.9f,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",names[k],h,d,j,mnames[m],elapsed,(unsigned long long)ct.fm,(unsigned long long)ct.fa,(unsigned long long)ct.sm,(unsigned long long)ct.ea,(unsigned long long)ct.em,(unsigned long long)ct.wide_products,(unsigned long long)ct.wide_reductions);}free(f.t);if(small)break;}return 0;}
