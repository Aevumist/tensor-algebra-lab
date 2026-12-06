/* Public program-structure specialization experiment.  Reuses the exact field,
 * complete ExtAlu source-order residuals and independent point oracle from
 * joint-skip.c. No upstream prover integration or private data. */
#define main joint_skip_original_main
#include "joint-skip.c"
#undef main

#define NV 12
#define PMODES 6
static const char *pnames[PMODES]={"SelectorWide","PlanDirect","PlanAlias","PlanLinear","PlanControl","JointSelector"};

typedef struct {int k,group;F c,values[32];} PGate;
typedef struct {
 PGate gate[4][5];
 uint8_t free_col[NV],nfree,period[NV],need[NV],base_need[NV];
 F map[NV][NV]; /* original vector = sum map[original][basis] * basis */
 F prep[16][40];
 uint8_t rn[NV],rb[NV][NV],cn[NV],cv[NV][NV],isfree[NV],covered[4][2];
} BlockPlan;
typedef struct {size_t nb,h;BlockPlan *blocks;size_t basis,transforms,period_words,checks;uint64_t bytes;} ProgramPlan;
static int mcol(int v,int j){return (v/3)*25+(v%3)*5+j;}
static int acol(int v){return (v/3)*25+21+v%3;}
static F rv(const F *raw,size_t real,int j,int c){return (size_t)j<real?raw[j*W+c]:0;}
static int populated(const F*raw,size_t real,int row,int v){int s=v/3;F sum=0;for(int g=15;g<19;g++)sum=fadd(sum,rv(raw,real,row,s*25+g));assert(sum<=1);return sum;}
/* The padding bit distinguishes address zero from an unpopulated slot. */
static int same_address(const F *raw,size_t real,int v,int j,int u,int k){int x=populated(raw,real,j,v),y=populated(raw,real,k,u);return x==y&&(!x||rv(raw,real,j,acol(v))==rv(raw,real,k,acol(u)));}
static int same_column(const F *raw,size_t real,int v,int u){for(int j=0;j<16;j++)if(!same_address(raw,real,v,j,u,j))return 0;return 1;}
static F axpy(F a,F c,F b){if(!c)return a;if(c==1)return fadd(a,b);if(c==P-1)return fsub(a,b);return fadd(a,fm(c,b));}
static E eaxpy(E a,F c,E b){if(!c)return a;if(c==1)return add(a,b);if(c==P-1)return sub(a,b);return add(a,scale(b,c));}
static F linear_value(const F *raw,size_t real,int row,int j,const BlockPlan*p,int v){F out=0;int started=0;for(int i=0;i<p->rn[v];i++){int b=p->rb[v][i];F x=rv(raw,real,row,mcol(p->free_col[b],j)),c=p->map[v][b];if(!started){out=c==1?x:c==P-1?fsub(0,x):fm(c,x);started=1;}else out=axpy(out,c,x);}return out;}
static int free_index(const BlockPlan*p,int v){for(int b=0;b<p->nfree;b++)if(p->free_col[b]==v)return b;return -1;}
/* No witness values are used to build a plan. Linear equations are derived only
 * from public address sequences, padding bits, and uniform add/sub instructions. */
static void block_plan(const F *raw,size_t real,int mode,BlockPlan*p){
 memset(p,0,sizeof(*p));
 for(size_t r=0;r<real;r++)for(int s=0;s<4;s++)memcpy(p->prep[r]+10*s,raw+r*W+s*25+15,10*sizeof(F));
 for(int s=0;s<4;s++){
  F in[5][16]={{0}};for(size_t j=0;j<real;j++){const F*t=p->prep[j]+10*s;in[0][j]=fadd(fadd(t[0],t[1]),fadd(t[2],t[3]));in[1][j]=t[0];in[2][j]=t[1];in[3][j]=t[2];in[4][j]=fadd(t[4],t[5]);}
  for(int g=0;g<5;g++){
   PGate*q=&p->gate[s][g];q->k=classify(in[g],&q->c);
   if(!q->k||(q->k==1&&g<3)){if(g==0&&q->k==1)assert(q->c==1);continue;}
   q->group=g>=3&&q->k==2?2:1;
   if(q->k==2)transform(in[g],q->values,q->group);else for(int j=0;j<16*q->group;j++)q->values[j]=q->c;
   if(g)for(int v=3*s;v<3*s+3;v++)p->need[v]=MAX(p->need[v],q->group);
  }
 }
 F a[96][NV]={{0}};int nr=0;
 if(mode>=2){
  for(int v=0;v<NV;v++){
   int any=0;for(int j=0;j<16;j++)any|=populated(raw,real,j,v);
   if(!any){a[nr++][v]=1;continue;}
   for(int u=0;u<v;u++)if(same_column(raw,real,v,u)){a[nr][v]=1;a[nr++][u]=P-1;break;}
  }
 }
 if(mode==3){
  for(int s=0;s<4;s++){
   int op=-1,ok=1;
   for(int j=0;j<16;j++)if(populated(raw,real,j,s*3)){
    int cur=rv(raw,real,j,s*25+15)?0:rv(raw,real,j,s*25+16)?1:2;
    if(cur>1||(op>=0&&op!=cur)){ok=0;break;}op=cur;
   }
   if(ok&&op>=0){a[nr][s*3]=1;a[nr][s*3+1]=P-1;a[nr++][s*3+2]=op?1:P-1;}
  }
 }
 /* Pivot out inactive columns first; preserve directly needed nonlinear inputs
  * when possible. Right-to-left within a priority makes address representatives
  * deterministic. Exact field RREF; no floating-point rank decisions. */
 int piv[NV],rank=0;for(int v=0;v<NV;v++)piv[v]=-1;
 for(int priority=0;priority<3;priority++)for(int v=NV-1;v>=0;v--)if(p->need[v]==priority){
  int r=rank;while(r<nr&&!a[r][v])r++;if(r==nr)continue;
  for(int c=0;c<NV;c++){F t=a[r][c];a[r][c]=a[rank][c];a[rank][c]=t;}
  if(a[rank][v]!=1){F invp=inv(a[rank][v]);for(int c=0;c<NV;c++)a[rank][c]=fm(a[rank][c],invp);}
  for(int rr=0;rr<nr;rr++)if(rr!=rank&&a[rr][v]){F k=fsub(0,a[rr][v]);for(int c=0;c<NV;c++)a[rr][c]=axpy(a[rr][c],k,a[rank][c]);}
  piv[v]=rank++;
 }
 for(int v=0;v<NV;v++)if(piv[v]<0){int b=p->nfree++;p->free_col[b]=v;p->map[v][b]=1;p->isfree[v]=1;}
 for(int v=0;v<NV;v++)if(piv[v]>=0)for(int b=0;b<p->nfree;b++)p->map[v][b]=fsub(0,a[piv[v]][p->free_col[b]]);
 /* Use the relation certificate to omit an identically zero linear residual,
  * including blocks in which only padding makes its selector nonconstant. */
 if(mode==3)for(int s=0;s<4;s++)for(int g=1;g<=2;g++){
  int ok=1;for(int b=0;b<p->nfree;b++){F z=fsub(p->map[s*3][b],p->map[s*3+1][b]);z=g==1?fsub(z,p->map[s*3+2][b]):fadd(z,p->map[s*3+2][b]);if(z){ok=0;break;}}
  if(ok){p->covered[s][g-1]=1;p->gate[s][g].group=0;}
 }
 memset(p->need,0,sizeof(p->need));for(int s=0;s<4;s++)for(int g=1;g<5;g++)for(int v=3*s;v<3*s+3;v++)p->need[v]=MAX(p->need[v],p->gate[s][g].group);
 for(int v=0;v<NV;v++)for(int b=0;b<p->nfree;b++)if(p->map[v][b]){p->rb[v][p->rn[v]++]=b;p->cv[b][p->cn[b]++]=v;}
 for(int b=0;b<p->nfree;b++){
  int v=p->free_col[b];p->period[b]=16;
  if(mode>=2)for(int m=1;m<16;m*=2){int ok=1;for(int j=m;j<16;j++)if(!same_address(raw,real,v,j,v,j%m)){ok=0;break;}if(ok){p->period[b]=m;break;}}
  for(int u=0;u<NV;u++)if(p->map[u][b])p->base_need[b]=MAX(p->base_need[b],p->need[u]);
 }
}
static ProgramPlan make_plan(const Fixture*f,int mode){ProgramPlan p={.nb=f->nb,.h=f->h,.bytes=f->nb*sizeof(BlockPlan)};p.blocks=calloc(p.nb,sizeof(BlockPlan));assert(p.blocks);for(size_t x=0;x<p.nb;x++){size_t real=f->h-x*16;if(real>16)real=16;BlockPlan*q=p.blocks+x;block_plan(f->raw+x*16*W,real,mode,q);p.basis+=q->nfree;for(int b=0;b<q->nfree;b++){p.transforms+=q->base_need[b]!=0;p.period_words+=q->period[b];}p.checks+=(NV-q->nfree)*16*5;for(int b=0;b<q->nfree;b++)p.checks+=(16-q->period[b])*5;}return p;}
static void drop_plan(ProgramPlan*p){free(p->blocks);}
/* Verify every omitted witness coordinate and every periodic repetition.
 * Inconsistent inputs are rejected before optimized message generation. */
static int check_block(const F *raw,size_t real,const BlockPlan*p){
 for(size_t r=0;r<real;r++)for(int s=0;s<4;s++)if(memcmp(p->prep[r]+10*s,raw+r*W+s*25+15,10*sizeof(F)))return 0;
 for(int v=0;v<NV;v++)if(!p->isfree[v])for(int r=0;r<16;r++)for(int j=0;j<5;j++){INC(linear_checks,1);if(rv(raw,real,r,mcol(v,j))!=linear_value(raw,real,r,j,p,v))return 0;}
 for(int b=0;b<p->nfree;b++){int v=p->free_col[b],m=p->period[b];for(int r=m;r<16;r++)for(int j=0;j<5;j++){INC(linear_checks,1);if(rv(raw,real,r,mcol(v,j))!=rv(raw,real,r%m,mcol(v,j)))return 0;}}
 /* Constant nonzero linear constraints also have to hold on D, including
  * the direct comparator; no reliance on skipped assertion values. */
 for(int s=0;s<4;s++)for(int g=1;g<3;g++)if(p->gate[s][g].k==1&&!p->covered[s][g-1]){for(int r=0;r<16;r++)for(int j=0;j<5;j++){
  F o=rv(raw,real,r,s*25+j),a=rv(raw,real,r,s*25+5+j),b=rv(raw,real,r,s*25+10+j);
  INC(linear_checks,1);if(o!=(g==1?fadd(a,b):fsub(a,b)))return 0;
 }}return 1;
}
static void ntt_small(F*a,int n,const F r[16]){if(n<=1)return;INC(fft,1);for(int i=1,j=0;i<n;i++){int b=n/2;while(j&b){j^=b;b>>=1;}j^=b;if(i<j){F t=a[i];a[i]=a[j];a[j]=t;}}for(int l=2;l<=n;l*=2)for(int i=0;i<n;i+=l){F u=a[i],v=a[i+l/2];a[i]=fadd(u,v);a[i+l/2]=fsub(u,v);for(int j=1;j<l/2;j++){u=a[i+j];v=fm(a[i+j+l/2],r[j*16/l]);a[i+j]=fadd(u,v);a[i+j+l/2]=fsub(u,v);}}}
static F small_tw[5][2][16];
static void small_plan(void){for(int lg=0;lg<=4;lg++){int n=1<<lg;F iv=inv(n);for(int c=0;c<2;c++){F g=powf_(3,(c+1)*16/n);for(int j=0;j<n;j++)small_tw[lg][c][j]=fm(iv,powf_(g,j));}}}
static void period_transform(F in[16],F out[32],int n,int nc){if(n==16){transform(in,out,nc);return;}if(n==1){for(int j=0;j<16*nc;j++)out[j]=in[0];return;}int lg=0;while((1<<lg)<n)lg++;ntt_small(in,n,iroot);for(int c=0;c<nc;c++){F a[16];for(int j=0;j<n;j++)a[j]=fm(in[j],small_tw[lg][c][j]);ntt_small(a,n,root);for(int j=0;j<16;j++)out[c*16+j]=a[j%n];}}
static void planned_residual(const F*raw,size_t real,const BlockPlan*p,F out[2][32][N],uint8_t active[2][32][N]){
 F base[NV][5][32]={0},v[NV][5][32]={0};memset(out,0,2*32*N*sizeof(F));memset(active,0,2*32*N);
 for(int b=0;b<p->nfree;b++)if(p->base_need[b])for(int j=0;j<5;j++){F in[16]={0};for(int r=0;r<p->period[b];r++)in[r]=rv(raw,real,r,mcol(p->free_col[b],j));period_transform(in,base[b][j],p->period[b],p->base_need[b]);}
 for(int u=0;u<NV;u++)if(p->need[u]){for(int j=0;j<5;j++){int started=0;for(int ii=0;ii<p->rn[u];ii++){int b=p->rb[u][ii];F k=p->map[u][b];if(!started&&k==1){memcpy(v[u][j],base[b][j],16*p->need[u]*sizeof(F));started=1;continue;}for(int r=0;r<16*p->need[u];r++){F x=base[b][j][r];if(started)v[u][j][r]=axpy(v[u][j][r],k,x);else v[u][j][r]=k==1?x:k==P-1?fsub(0,x):fm(k,x);}started=1;}}}
 for(int s=0;s<4;s++)for(int g=0;g<5;g++){
  const PGate*q=&p->gate[s][g];if(!q->group){INC(skipped,1);continue;}
  int gg=q->group-1;for(int r=0;r<16*q->group;r++){
   F o[5],a[5],b[5],rr[5];for(int j=0;j<5;j++){o[j]=v[s*3][j][r];a[j]=v[s*3+1][j][r];b[j]=v[s*3+2][j][r];}F gate=q->values[r];
   if(!g)rr[0]=fm(gate,fsub(gate,1));else if(g==1)for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(fadd(a[j],b[j]),o[j]));else if(g==2)for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(a[j],fadd(b[j],o[j])));else if(g==3){ring(a,b,rr);for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(rr[j],o[j]));}else{ring(b,o,rr);for(int j=0;j<5;j++)rr[j]=fm(gate,fsub(a[j],rr[j]));}
   for(int j=0;j<rlen[g];j++){int k=s*21+rstart[g]+j;out[gg][r][k]=rr[j];active[gg][r][k]=1;INC(terms,1);}
  }
 }
}
/* Preserve all beta powers: only the linear form is transposed through the
 * exact program map. Cache no challenge-dependent data between proofs. */
static void planned_b(const F*raw,size_t real,const BlockPlan*p,const E beta[W],E eq,E bval[16]){
 E wt[W];int cols[W],n=0;
 for(int b=0;b<p->nfree;b++)for(int j=0;j<5;j++){E w=zero;int started=0;for(int ii=0;ii<p->cn[b];ii++){int u=p->cv[b][ii];F k=p->map[u][b];if(!started){w=k==1?beta[mcol(u,j)]:k==P-1?sub(zero,beta[mcol(u,j)]):scale(beta[mcol(u,j)],k);started=1;}else w=eaxpy(w,k,beta[mcol(u,j)]);}wt[n]=w;cols[n++]=mcol(p->free_col[b],j);}
 for(int s=0;s<4;s++)for(int j=15;j<25;j++){wt[n]=beta[s*25+j];cols[n++]=s*25+j;}
 for(size_t r=0;r<real;r++){F vals[W];for(int i=0;i<n;i++)vals[i]=raw[r*W+cols[i]];bval[r]=add(bval[r],mul(dot(vals,NULL,wt,n),eq));}
}
static void planned_fold(const F*raw,size_t real,const BlockPlan*p,const E l[16],E*out){
 E basis[NV][5];
 for(int b=0;b<p->nfree;b++){int m=p->period[b];E w[16];memcpy(w,l,m*sizeof(E));for(int r=m;r<16;r++)w[r%m]=add(w[r%m],l[r]);for(int j=0;j<5;j++){F a[16];for(int r=0;r<m;r++)a[r]=rv(raw,real,r,mcol(p->free_col[b],j));basis[b][j]=dot(a,NULL,w,m);}}
 for(int u=0;u<NV;u++)for(int j=0;j<5;j++){E v=zero;int started=0;for(int ii=0;ii<p->rn[u];ii++){int b=p->rb[u][ii];F k=p->map[u][b];E x=basis[b][j];if(!started){v=k==1?x:k==P-1?sub(zero,x):scale(x,k);started=1;}else v=eaxpy(v,k,x);}out[mcol(u,j)]=v;}
 for(int s=0;s<4;s++)for(int j=15;j<25;j++){F a[16];for(int r=0;r<16;r++)a[r]=rv(raw,real,r,s*25+j);out[s*25+j]=dot(a,NULL,l,16);}
}
static int planned_compute(const Fixture*f,const ProgramPlan*p,int mode,Result*res,int folds){
 if(mode==0||mode==5){compute(f,mode==0?1:3,res,folds);return 1;}
 if(p->h!=f->h||p->nb!=f->nb)return 0;
 /* Preflight belongs to the timed candidate. A corrupt or inconsistent input
  * does not get a reduced statement or a different successful proof. */
 for(size_t x=0;x<f->nb;x++){size_t n=f->h-16*x;if(n>16)n=16;if(!check_block(f->raw+16*x*W,n,p->blocks+x))return 0;}
 memset(res,0,sizeof(*res));res->nb=f->nb;E w[N],beta[W],a[2][32]={0},b[16]={0};weights(f->alpha,w,N);weights(f->beta,beta,W);
 for(size_t x=0;x<f->nb;x++){size_t n=f->h-16*x;if(n>16)n=16;const F*raw=f->raw+16*x*W;const BlockPlan*q=p->blocks+x;F rr[2][32][N];uint8_t ac[2][32][N];planned_residual(raw,n,q,rr,ac);
  if(mode>=2&&mode<=3&&q->nfree<NV)planned_b(raw,n,q,beta,f->eq[x],b);else for(size_t j=0;j<n;j++)b[j]=add(b[j],mul(dot(raw+j*W,NULL,beta,W),f->eq[x]));
  for(int g=0;g<2;g++)for(int j=0;j<16*(g+1);j++){int any=0;for(int k=0;k<N;k++)any|=ac[g][j][k];if(any)a[g][j]=add(a[g][j],mul(dot(rr[g][j],ac[g][j],w,N),f->eq[x]));}
 }
 E inner[46]={0},elo[16],bc[16];quotient(a,inner);ecoef(b,bc,-1);ecoef(f->low,elo,-1);for(int i=0;i<16;i++)inner[i]=add(inner[i],bc[i]);for(int i=0;i<16;i++)for(int j=0;j<46;j++)res->coeff[i+j]=add(res->coeff[i+j],mul(elo[i],inner[j]));for(int i=0;i<61;i+=16)res->claim=add(res->claim,res->coeff[i]);res->claim=scale(res->claim,16);
 if(folds){E l[16];lage(f->r0,l);res->fold=calloc(f->nb*W,sizeof(E));assert(res->fold);for(size_t x=0;x<f->nb;x++){size_t real=f->h-16*x;if(real>16)real=16;const F*raw=f->raw+16*x*W;if(mode>=2&&mode<=3)planned_fold(raw,real,p->blocks+x,l,res->fold+x*W);else for(int k=0;k<W;k++){F row[16]={0};for(size_t j=0;j<real;j++)row[j]=raw[j*W+k];res->fold[x*W+k]=dot(row,NULL,l,16);}}}
 return 1;
}
/* shape 0 reproduces the PUBLIC four_ops test's instruction/address/mult pattern;
 * only our generated operand values and challenges differ. shape 1 gives
 * shared operands with rotated opcodes, shape 2 distinct operands, shape 3
 * repeated constant/periodic addresses, shape 4 partial padded slot and
 * mixed source-like instructions. All except actual 1000-row shape 0 are
 * deliberately synthetic structural controls or scaled variants. */
static Fixture program_fixture(size_t real,int shape,uint64_t seed,int pad){size_t h=pad?((real+31)/32)*32:real;if(h<16&&pad)h=16;Fixture f=fixture(h,0,seed);memset(f.raw,0,h*W*sizeof(F));rng=seed^UINT64_C(0xd1b54a32d192ed03);E per_a[8],per_b[8],per_q[8];for(int k=0;k<8;k++){per_b[k]=randome();per_q[k]=randome();per_a[k]=mul(per_b[k],per_q[k]);}
 for(size_t row=0;row<real;row++){
  E q=randome(),b=randome(),a=mul(b,q);F ba=(F)(6*row),bb=ba+1;
  if(shape==3){int period=1<<((row/16)%4),i=row%period;q=per_q[i];b=per_b[i];a=per_a[i];ba=(F)(2*i);bb=ba+1;}
  for(int s=0;s<4;s++){
   if(shape==4&&row+1==real&&s>=2)continue;
   E aa=a,bbv=b,qq=q;int op=shape==0||shape==3?s:(int)((row+s)%4);F ia=ba,ib=bb,io=(F)(6*row+2+s);
   if(shape==2){qq=randome();bbv=randome();aa=mul(bbv,qq);ia=(F)(12*row+3*s);ib=ia+1;io=ia+2;}
   if(shape==3)io=(F)(16+4*row+s);
   if(shape==4){/* some div gates are 0 or 2, all source domains valid */if(row%11==0)op=0;}
   F*t=f.raw+row*W+s*25;E o=op==0?add(aa,bbv):op==1?sub(aa,bbv):op==2?mul(aa,bbv):qq;memcpy(t,o.x,20);memcpy(t+5,aa.x,20);memcpy(t+10,bbv.x,20);t[15+op]=1;t[21]=io;t[22]=ia;t[23]=ib;t[24]=1;
   if(op==3){t[19]=1;if(shape==4){if(row%5==0){t[19]=0;t[24]=0;}if(row%7==0)t[20]=1;}}
  }
 }return f;
}
static void pvalidate(void){int fixtures=0,paths=0,neg=0;size_t hs[]={1,15,16,17,33,65};for(int sh=0;sh<5;sh++)for(int i=0;i<6;i++){
 Fixture f=program_fixture(hs[i],sh,100+sh*6+i,i%2==1);if(i==0)f.alpha=zero;if(i==1)f.alpha=one;if(i==2)f.r0=lift(root[7]);if(i==3)f.r0=zero;if(i==4)f.eq[0]=zero;
 Result a,b;compute(&f,0,&a,1);for(int m=1;m<PMODES;m++){ProgramPlan p={0};if(m!=5)p=make_plan(&f,m==4?1:m);assert(planned_compute(&f,&p,m,&b,1));same(&a,&b,1);free(b.fold);drop_plan(&p);paths++;}
 for(F x=0;x<64;x++)assert(eqe(horner(a.coeff,61,lift(x)),oracle(&f,x)));E c=zero;for(int j=0;j<16;j++)c=add(c,oracle(&f,root[j]));assert(eqe(a.claim,c));E l[16];lage(f.r0,l);for(size_t k=0;k<f.nb;k++)for(int u=0;u<W;u++){E v=zero;for(int j=0;j<16&&16*k+j<f.h;j++)v=add(v,scale(l[j],f.raw[(16*k+j)*W+u]));assert(eqe(v,a.fold[k*W+u]));}
 ProgramPlan p=make_plan(&f,3);for(int v=0;v<NV;v++)if(free_index(p.blocks,v)<0){size_t k=mcol(v,0);F old=f.raw[k];f.raw[k]=fadd(old,1);Result sentinel={.nb=123};assert(!planned_compute(&f,&p,3,&sentinel,1)&&sentinel.nb==123);f.raw[k]=old;neg++;break;}
 /* New independent witness/challenges, identical public program. */
 Fixture other=program_fixture(hs[i],sh,987+sh*6+i,i%2==1);ProgramPlan p2=make_plan(&other,3);assert(p.nb==p2.nb&&p.bytes==p2.bytes&&!memcmp(p.blocks,p2.blocks,p.bytes));Result d,e;compute(&other,0,&d,1);assert(planned_compute(&other,&p,3,&e,1));same(&d,&e,1);free(d.fold);free(e.fold);
 F oldprep=other.raw[21];other.raw[21]=fadd(oldprep,1);Result sent={.nb=456};assert(!planned_compute(&other,&p,3,&sent,1)&&sent.nb==456);other.raw[21]=oldprep;drop_plan(&p2);release_fixture(&other);
 drop_plan(&p);free(a.fold);release_fixture(&f);fixtures++;
 }
 /* independent periodic transform comparison at all permitted sizes */
 for(int n=1;n<=16;n*=2)for(int s=0;s<32;s++){F a[16]={0},b[16],x[32],y[32];for(int j=0;j<n;j++)a[j]=randomf();for(int j=n;j<16;j++)a[j]=a[j%n];memcpy(b,a,64);transform(a,x,2);period_transform(b,y,n,2);assert(!memcmp(x,y,sizeof(x)));}
 fprintf(stderr,"validated %d fixtures, %d alternate paths, %d independent points, %d witness rejection checks, 30 plan reuse and 30 stale public plan rejection checks, 160 periodic transform cases\n",fixtures,paths,fixtures*80,neg);
}
int main(int argc,char**argv){plan();small_plan();pvalidate();int rep=argc>1?atoi(argv[1]):3;uint64_t seed=argc>2?strtoull(argv[2],NULL,10):123;int fresh=argc>3?atoi(argv[3]):0,small=argc>4?atoi(argv[4]):0;puts("shape,real,height,rep,mode,seconds,plan_seconds,plan_bytes,basis,needed_basis,period_words,planned_checks,mul,add,wide,red,fft,terms,skipped,linear_checks");for(int sh=0;sh<5;sh++)for(int hi=0;hi<3;hi++){
 size_t h=small?33:(size_t[]){1000,4093,16384}[hi];Fixture f=program_fixture(h,sh,seed+sh*11+hi,1);Result a,b;compute(&f,1,&a,1);ProgramPlan p[PMODES]={0};double setup[PMODES]={0};for(int m=1;m<PMODES-1;m++){double t=now();p[m]=make_plan(&f,m==4?1:m);setup[m]=now()-t;}
 for(int j=0;j<rep;j++)for(int q=0;q<PMODES;q++){int m=(q+j+seed%PMODES)%PMODES;ProgramPlan z={0};memset(&ct,0,sizeof(ct));double start=now();double ps=setup[m];const ProgramPlan*pp=&p[m];if(fresh&&m&&m!=5){double t=now();z=make_plan(&f,m==4?1:m);ps=now()-t;pp=&z;}assert(planned_compute(&f,pp,m,&b,1));if(fresh&&m&&m!=5)drop_plan(&z);double elapsed=now()-start;same(&a,&b,1);printf("%d,%zu,%zu,%d,%s,%.9f,%.9f,%"PRIu64",%zu,%zu,%zu,%zu,%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64"\n",sh,h,f.h,j,pnames[m],elapsed,ps,pp->bytes,pp->basis,pp->transforms,pp->period_words,pp->checks,ct.mul,ct.add,ct.wide,ct.red,ct.fft,ct.terms,ct.skipped,ct.linear_checks);fflush(stdout);free(b.fold);}
 for(int m=1;m<PMODES;m++)drop_plan(&p[m]);free(a.fold);release_fixture(&f);if(small)break;}return 0;}
