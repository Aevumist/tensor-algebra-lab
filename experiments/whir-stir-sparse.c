/* Standalone exact STIR weight absorption for subgroup queries.
 * Independent public synthetic data, KoalaBear coordinates; no protocol changes.
 * Build: cc -O3 -std=c11 -Wall -Wextra -Werror stir.c -o stir
 */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define P UINT32_C(2130706433)
#define K 5

typedef struct {uint32_t c[K];} E;
typedef struct {size_t index; E coeff;} Query;
typedef struct {uint64_t mul,add;} Ledger;
static Ledger ledger; static int count_ops;
static inline uint32_t add(uint32_t a,uint32_t b){if(count_ops)ledger.add++;uint32_t t=a+b;return t>=P?t-P:t;}
static inline uint32_t sub(uint32_t a,uint32_t b){if(count_ops)ledger.add++;return a>=b?a-b:P-(b-a);}
static inline uint32_t mul(uint32_t a,uint32_t b){if(count_ops)ledger.mul++;return (uint32_t)((uint64_t)a*b%P);}
static uint32_t powf_(uint32_t a,size_t n){uint32_t r=1;while(n){if(n&1)r=mul(r,a);n>>=1;if(n)a=mul(a,a);}return r;}
static inline E ea(E a,E b){E r;for(int i=0;i<K;i++)r.c[i]=add(a.c[i],b.c[i]);return r;}
static inline E es(E a,E b){E r;for(int i=0;i<K;i++)r.c[i]=sub(a.c[i],b.c[i]);return r;}
static inline E en(E a){return es((E){{0}},a);}
static inline E em(E a,uint32_t b){if(b==1)return a;if(b==P-1)return en(a);E r;for(int i=0;i<K;i++)r.c[i]=mul(a.c[i],b);return r;}
static uint32_t root(unsigned lg){assert(lg<=24);if(!lg)return 1;for(uint32_t a=2;a<P;a++){uint32_t g=powf_(a,(P-1)>>lg);if(powf_(g,(size_t)1<<(lg-1))==P-1){assert(powf_(g,(size_t)1<<lg)==1);return g;}}abort();}
static void *alloc(size_t n,size_t s){void *p=calloc(n?n:1,s);assert(p);return p;}
static uint64_t rng=20261205;
static uint32_t rand32(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return (uint32_t)rng;}
static E rand_e(void){E e;for(int i=0;i<K;i++)e.c[i]=rand32()%P;return e;}
static int cmp(const void *a,const void *b){size_t x=((const Query *)a)->index,y=((const Query *)b)->index;return (x>y)-(x<y);}
static Query *merge(const Query *q,size_t *n,size_t d){Query *a=alloc(*n,sizeof(*a));if(*n)memcpy(a,q,*n*sizeof(*a));qsort(a,*n,sizeof(*a),cmp);size_t t=0;for(size_t j=0;j<*n;j++){assert(a[j].index<d);if(t&&a[t-1].index==a[j].index)a[t-1].coeff=ea(a[t-1].coeff,a[j].coeff);else a[t++]=a[j];}*n=t;return a;}
static size_t rev(size_t x,unsigned l){size_t y=0;while(l--){y=(y<<1)|(x&1);x>>=1;}return y;}
/* Strong direct reference: merge duplicate frequencies, propagate weighted
 * extension coefficients by BASE-field roots, no materialized tables. */
static void direct(E *w,size_t n,size_t d,uint32_t g,const Query *q,size_t m){Query *a=merge(q,&m,d);for(size_t j=0;j<m;j++){uint32_t x=powf_(g,a[j].index);E t=a[j].coeff;for(size_t i=0;i<n;i++){w[i]=ea(w[i],t);if(i+1<n)t=em(t,x);}}free(a);}
/* Independently indexed small oracle: no frequency merging or recurrence. */
static void oracle(E *w,size_t n,size_t d,uint32_t g,const Query *q,size_t m){for(size_t i=0;i<n;i++)for(size_t j=0;j<m;j++)w[i]=ea(w[i],em(q[j].coeff,powf_(g,(i*q[j].index)%d)));}
/* DIT sparse-input and prefix-output pruning. Active flags depend only on
 * public frequency support, not on coefficients or witness values. All retained
 * block outputs are potentially active; no test for value cancellation. */
static void fft(E *w,size_t n,unsigned dl,uint32_t g,const Query *q,size_t m,int sparse,int prefix){
    size_t d=(size_t)1<<dl;assert(n&&n<=d&&!(n&(n-1)));if(!m)return;
    Query *v=merge(q,&m,d);E *a=alloc(d,sizeof(*a));unsigned char *active=alloc(d,1);uint32_t *tw=alloc((!prefix||d/2<n?d/2:n),sizeof(*tw));
    if(!sparse)memset(active,1,d);
    for(size_t j=0;j<m;j++){size_t i=rev(v[j].index,dl);a[i]=v[j].coeff;active[i]=1;}
    free(v);
    for(size_t len=2;len<=d;len*=2){size_t half=len/2,lim=prefix&&n<half?n:half;int both_outputs=!prefix||len<=n;
        uint32_t s=powf_(g,d/len);tw[0]=1;for(size_t j=1;j<lim;j++)tw[j]=mul(tw[j-1],s);
        for(size_t b=0;b<d;b+=len){int left=active[b],right=active[b+half];active[b]=(unsigned char)(left||right);if(!left&&!right)continue;
            if(left&&right){for(size_t j=0;j<lim;j++){E x=a[b+j],y=em(a[b+j+half],tw[j]);a[b+j]=ea(x,y);if(both_outputs)a[b+j+half]=es(x,y);}}
            else if(left){if(both_outputs)for(size_t j=0;j<lim;j++)a[b+j+half]=a[b+j];}
            else{for(size_t j=0;j<lim;j++){E y=em(a[b+j+half],tw[j]);a[b+j]=y;if(both_outputs)a[b+j+half]=en(y);}}
        }
    }
    if(active[0])for(size_t i=0;i<n;i++)w[i]=ea(w[i],a[i]);
    free(tw);free(active);free(a);
}
static void assert_same(E *a,E *b,size_t n){assert(!memcmp(a,b,n*sizeof(*a)));}
static unsigned checks;
static void check(unsigned dl,unsigned nl,Query *q,size_t m){size_t d=(size_t)1<<dl,n=(size_t)1<<nl;uint32_t g=root(dl);E *a=alloc(n,sizeof(E)),*b=alloc(n,sizeof(E)),*c=alloc(n,sizeof(E));for(size_t i=0;i<n;i++)a[i]=rand_e();memcpy(b,a,n*sizeof(E));memcpy(c,a,n*sizeof(E));oracle(a,n,d,g,q,m);direct(b,n,d,g,q,m);assert_same(a,b,n);fft(c,n,dl,g,q,m,1,1);assert_same(a,c,n);checks++;free(a);free(b);free(c);}
static void tests(void){for(unsigned dl=0;dl<=5;dl++){size_t d=(size_t)1<<dl;for(unsigned nl=0;nl<=dl;nl++){check(dl,nl,NULL,0);for(size_t i=0;i<d;i++){Query q={i,{{1,2,3,P-1,0}}};check(dl,nl,&q,1);}for(unsigned trial=0;trial<8;trial++){Query q[20];for(size_t j=0;j<20;j++)q[j]=(Query){rand32()%d,rand_e()};q[1].index=q[0].index;q[1].coeff=en(q[0].coeff);q[2].coeff=(E){{0}};check(dl,nl,q,20);}}}fprintf(stderr,"small oracle cases=%u\n",checks);}
static double now(void){struct timespec ts;assert(!clock_gettime(CLOCK_MONOTONIC,&ts));return ts.tv_sec+ts.tv_nsec*1e-9;}
static void run(int mode,E*w,size_t n,unsigned dl,uint32_t g,Query*q,size_t m){if(mode==0)direct(w,n,(size_t)1<<dl,g,q,m);else fft(w,n,dl,g,q,m,mode!=1,mode!=3);}
static void bench(unsigned dl,unsigned nl,size_t m,int reps){size_t d=(size_t)1<<dl,n=(size_t)1<<nl;uint32_t g=root(dl);Query *q=alloc(m,sizeof(*q));E *initial=alloc(n,sizeof(E)),*expected=alloc(n,sizeof(E)),*actual=alloc(n,sizeof(E));for(size_t j=0;j<m;j++)q[j]=(Query){rand32()%d,rand_e()};for(size_t i=0;i<n;i++)initial[i]=rand_e();if(m>3){q[1].index=q[0].index;q[2].index=0;q[3].index=d/2;}memcpy(expected,initial,n*sizeof(E));direct(expected,n,d,g,q,m);
    // mode 0 direct, 1 dense prefix, 2 sparse prefix, 3 sparse full output.
    for(int mode=0;mode<4;mode++){memcpy(actual,initial,n*sizeof(E));ledger=(Ledger){0};count_ops=1;run(mode,actual,n,dl,g,q,m);count_ops=0;assert_same(expected,actual,n);printf("count,%u,%u,%zu,%d,0,%"PRIu64",%"PRIu64",0\n",dl,nl,m,mode,ledger.mul,ledger.add);}
    for(int r=-1;r<reps;r++)for(int k=0;k<5;k++){int slot=(k+r+5)%5,mode=slot==4?2:slot;memcpy(actual,initial,n*sizeof(E));double t=now();run(mode,actual,n,dl,g,q,m);double elapsed=now()-t;assert_same(expected,actual,n);if(r>=0)printf("time,%u,%u,%zu,%d,%d,0,0,%.9f\n",dl,nl,m,slot,r,elapsed);}
    free(initial);free(expected);free(actual);free(q);
}
int main(int argc,char**argv){tests();if(argc>1&&!strcmp(argv[1],"check"))return 0;int reps=argc>1?atoi(argv[1]):3;assert(reps>0&&reps<=20);if(argc>2)rng=strtoull(argv[2],NULL,10);assert(rng);puts("kind,domain_log,output_log,queries,mode,round,base_mul,base_addsub,seconds");bench(19,18,256,reps);bench(16,12,60,reps);return 0;}
