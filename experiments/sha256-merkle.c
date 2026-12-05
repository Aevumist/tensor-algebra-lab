/* Independent synthetic SHA-256 compression/Merkle experiment.
 * Requires x86-64 SHA-NI, SSSE3, SSE4.1; OpenSSL is an oracle/control only.
 * Never use this raw zero-padding contract as a general-purpose hash API. */
#define _POSIX_C_SOURCE 200809L
#include <immintrin.h>
#include <openssl/sha.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <assert.h>
#include <inttypes.h>
#include <omp.h>

static const uint32_t IV[8]={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
static const uint32_t K[64]={
0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
typedef struct { uint8_t b[32]; } Digest;
_Static_assert(sizeof(Digest)==32,"digest layout");
typedef struct { __m128i a,b; } State;
static inline __m128i load(const void *p){return _mm_loadu_si128((const __m128i_u*)p);}
static inline void store(void *p,__m128i x){_mm_storeu_si128((__m128i_u*)p,x);}
static inline __m128i be(__m128i x){return _mm_shuffle_epi8(x,_mm_setr_epi8(3,2,1,0,7,6,5,4,11,10,9,8,15,14,13,12));}
static inline State initial(void){
    __m128i t=_mm_shuffle_epi32(load(IV),0xb1), b=_mm_shuffle_epi32(load(IV+4),0x1b);
    return (State){_mm_alignr_epi8(t,b,8),_mm_blend_epi16(b,t,0xf0)};
}
static inline void finish(State s,Digest *out){
    __m128i t=_mm_shuffle_epi32(s.a,0x1b),b=_mm_shuffle_epi32(s.b,0xb1);
    store(out->b,be(_mm_blend_epi16(t,b,0xf0)));store(out->b+16,be(_mm_alignr_epi8(b,t,8)));
}
static inline void msg_load(__m128i m[4],const uint8_t *x){for(int i=0;i<4;i++)m[i]=be(load(x+16*i));}
static inline __m128i advance(__m128i m[4],unsigned i){
    m[i]=_mm_sha256msg1_epu32(m[i],m[(i+1)&3]);
    m[i]=_mm_add_epi32(m[i],_mm_alignr_epi8(m[(i+3)&3],m[(i+2)&3],4));
    return m[i]=_mm_sha256msg2_epu32(m[i],m[(i+3)&3]);
}
#define INLINE __attribute__((always_inline)) inline
static INLINE void block1(State *s,const uint8_t *x){
    State v=*s; __m128i m[4]; msg_load(m,x);
    #pragma GCC unroll 16
    for(unsigned g=0;g<16;g++){
        unsigned i=g&3; __m128i w=g<4?m[i]:advance(m,i);w=_mm_add_epi32(w,load(K+4*g));
        v.b=_mm_sha256rnds2_epu32(v.b,v.a,w);
        v.a=_mm_sha256rnds2_epu32(v.a,v.b,_mm_shuffle_epi32(w,0x0e));
    }
    s->a=_mm_add_epi32(s->a,v.a);s->b=_mm_add_epi32(s->b,v.b);
}
static INLINE void block2(State *s,State *t,const uint8_t *x,const uint8_t *y){
    State v=*s,u=*t;__m128i m[4],n[4];msg_load(m,x);msg_load(n,y);
    #pragma GCC unroll 16
    for(unsigned g=0;g<16;g++){
        unsigned i=g&3;__m128i k=load(K+4*g);
        __m128i w=_mm_add_epi32(g<4?m[i]:advance(m,i),k), z=_mm_add_epi32(g<4?n[i]:advance(n,i),k);
        v.b=_mm_sha256rnds2_epu32(v.b,v.a,w);u.b=_mm_sha256rnds2_epu32(u.b,u.a,z);
        v.a=_mm_sha256rnds2_epu32(v.a,v.b,_mm_shuffle_epi32(w,0x0e));u.a=_mm_sha256rnds2_epu32(u.a,u.b,_mm_shuffle_epi32(z,0x0e));
    }
    s->a=_mm_add_epi32(s->a,v.a);s->b=_mm_add_epi32(s->b,v.b);
    t->a=_mm_add_epi32(t->a,u.a);t->b=_mm_add_epi32(t->b,u.b);
}
static void ssl_hash(const uint8_t *x,size_t blocks,Digest *d){
    SHA256_CTX c={0};memcpy(c.h,IV,sizeof IV);
    if(blocks==1)SHA256_Transform(&c,x);
    else if(blocks>1){if(!SHA256_Update(&c,x,64*blocks))abort();}
    store(d->b,be(load(c.h)));store(d->b+16,be(load(c.h+4)));
}
static void one(const uint8_t *x,size_t blocks,Digest *d){State s=initial();for(size_t i=0;i<blocks;i++)block1(&s,x+64*i);finish(s,d);}
static void two(const uint8_t *x,const uint8_t *y,size_t blocks,Digest *d,Digest *e){State s=initial(),t=initial();for(size_t i=0;i<blocks;i++)block2(&s,&t,x+64*i,y+64*i);finish(s,d);finish(t,e);}
static void *mem(size_t n){void *p=malloc(n?n:1);if(!p)abort();return p;}
static void gather(uint32_t *x,const uint32_t *a,size_t rows,size_t cols,size_t i,size_t words){
    for(size_t j=0;j<cols;j++)x[j]=a[j*rows+i];
    for(size_t j=cols;j<words;j++)x[j]=0;
}
/* Each work item owns two adjacent output nodes. Only fixed public
 * dimensions determine the schedule; no data-dependent deduplication. */
static void leaf_pair(int mode,const uint32_t *a,size_t rows,size_t cols,
                      size_t i,size_t blocks,uint32_t *x,uint32_t *y,Digest *d){
    gather(x,a,rows,cols,i,blocks*16);
    if(i+1<rows){
        gather(y,a,rows,cols,i+1,blocks*16);
        if(mode>=2){two((uint8_t*)x,(uint8_t*)y,blocks,d+rows+i,d+rows+i+1);return;}
        if(mode==0)ssl_hash((uint8_t*)y,blocks,d+rows+i+1);else one((uint8_t*)y,blocks,d+rows+i+1);
    }
    if(mode==0)ssl_hash((uint8_t*)x,blocks,d+rows+i);else one((uint8_t*)x,blocks,d+rows+i);
}
static void parent_pair(int mode,Digest *d,size_t j,size_t end){
    const uint8_t *input=(const uint8_t*)d+64*j;
    if(mode>=2&&j+1<end){two(input,input+64,1,d+j,d+j+1);return;}
    if(mode==0)ssl_hash(input,1,d+j);else one(input,1,d+j);
    if(j+1<end){if(mode==0)ssl_hash(input+64,1,d+j+1);else one(input+64,1,d+j+1);}
}
/* 0: OpenSSL, no per-leaf allocation; 1: same intrinsic serial;
 * 2: two-way independent SHA streams; 3: two-way, fused small subtrees.
 * All leaf/internal digests remain materialized at original heap indices.
 * Heap allocation of private scratch and the OpenMP region are timed. */
static void tree(int mode,const uint32_t *a,size_t rows,size_t cols,Digest *d){
    assert(rows&&(rows&(rows-1))==0);
    const size_t blocks=(cols+15)/16,words=blocks*16;
    const size_t tile=mode==3&&rows>=256?256:rows;
    #pragma omp parallel
    {
        uint32_t *x=mem(words*4),*y=mem(words*4);
        if(mode==3){
            #pragma omp for schedule(static)
            for(size_t start=0;start<rows;start+=tile){
                for(size_t i=start;i<start+tile;i+=2)leaf_pair(mode,a,rows,cols,i,blocks,x,y,d);
                for(size_t l=tile/2,base=(rows+start)/2;l;l/=2,base/=2)
                    for(size_t j=base;j<base+l;j+=2)parent_pair(mode,d,j,base+l);
            }
        }else{
            #pragma omp for schedule(static)
            for(size_t i=0;i<rows;i+=2)leaf_pair(mode,a,rows,cols,i,blocks,x,y,d);
        }
        const size_t first=mode==3?rows/tile/2:rows/2;
        for(size_t l=first;l;l/=2){
            if(l>=128){
                #pragma omp for schedule(static)
                for(size_t j=l;j<2*l;j+=2)parent_pair(mode,d,j,2*l);
            }else{
                #pragma omp single
                for(size_t j=l;j<2*l;j+=2)parent_pair(mode,d,j,2*l);
            }
        }
        free(x);free(y);
    }
}
static uint64_t rng=20261205;
static uint32_t random_word(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return (uint32_t)rng%2013265921u;}
static void check(void){
    uint8_t zero[64]={0};Digest d;static const uint8_t known[32]={0xda,0x56,0x98,0xbe,0x17,0xb9,0xb4,0x69,0x62,0x33,0x57,0x99,0x77,0x9f,0xbe,0xca,0x8c,0xe5,0xd4,0x91,0xc0,0xd2,0x62,0x43,0xba,0xfe,0xf9,0xea,0x18,0x37,0xa9,0xd8};
    one(zero,1,&d);assert(!memcmp(d.b,known,32));
    Digest e;two(zero,zero,1,&d,&e);assert(!memcmp(d.b,known,32)&&!memcmp(e.b,known,32));
    for(size_t rows=1;rows<=1024;rows*=2)for(size_t cols=0;cols<=65;cols++){
        uint32_t *a=mem(rows*cols*4);for(size_t i=0;i<rows*cols;i++)a[i]=cols%3==0?(i&1?2013265920u:0u):random_word();
        Digest *base=mem(2*rows*sizeof(Digest)),*cand=mem(2*rows*sizeof(Digest));tree(0,a,rows,cols,base);
        for(int m=1;m<=3;m++){memset(cand,0xa5,2*rows*sizeof(Digest));tree(m,a,rows,cols,cand);assert(!memcmp(base+1,cand+1,(2*rows-1)*sizeof(Digest)));}
        free(a);free(base);free(cand);
    }
    printf("verified %d complete trees per candidate plus known vector\n",11*66);
}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void bench(size_t rows,size_t cols,int reps){
    uint32_t *a=mem(rows*cols*4);for(size_t i=0;i<rows*cols;i++)a[i]=random_word();
    Digest *base=mem(2*rows*sizeof(Digest)),*cand=mem(2*rows*sizeof(Digest));tree(0,a,rows,cols,base);
    for(int m=0;m<4;m++){tree(m,a,rows,cols,cand);assert(!memcmp(base+1,cand+1,(2*rows-1)*sizeof(Digest)));}
    for(int r=0;r<reps;r++)for(int k=0;k<5;k++){
        int slot=(k+r)%5,m=slot==4?0:slot;
        double t=now();tree(m,a,rows,cols,cand);double elapsed=now()-t;
        assert(!memcmp(base+1,cand+1,(2*rows-1)*sizeof(Digest)));
        printf("%zu,%zu,%d,%d,%.9f\n",rows,cols,r,slot,elapsed);
    }
    free(a);free(base);free(cand);
}
typedef struct {size_t rows,cols;uint32_t *a;Digest *base,*cand;} Work;
static void bench_suite(int reps){
    Work w[6]={{262144,1,NULL,NULL,NULL},{262144,1,NULL,NULL,NULL},
      {262144,2,NULL,NULL,NULL},{262144,16,NULL,NULL,NULL},{16384,64,NULL,NULL,NULL},{1024,64,NULL,NULL,NULL}};
    for(int i=0;i<6;i++){
        Work *v=w+i;v->a=mem(v->rows*v->cols*4);v->base=mem(2*v->rows*sizeof(Digest));v->cand=mem(2*v->rows*sizeof(Digest));
        for(size_t j=0;j<v->rows*v->cols;j++)v->a[j]=random_word();
        tree(0,v->a,v->rows,v->cols,v->base);
    }
    for(int r=-1;r<reps;r++)for(int k=0;k<5;k++){
        int slot=(k+r+5)%5,m=slot==4?0:slot;
        double t=now();for(int i=0;i<6;i++)tree(m,w[i].a,w[i].rows,w[i].cols,w[i].cand);double elapsed=now()-t;
        for(int i=0;i<6;i++)assert(!memcmp(w[i].base+1,w[i].cand+1,(2*w[i].rows-1)*sizeof(Digest)));
        if(r>=0)printf("0,0,%d,%d,%.9f\n",r,slot,elapsed);
    }
    for(int i=0;i<6;i++){free(w[i].a);free(w[i].base);free(w[i].cand);}
}
int main(int argc,char **argv){
    if(!__builtin_cpu_supports("sha")||!__builtin_cpu_supports("sse4.1"))return 2;
    int threads=argc>2?atoi(argv[2]):1;if(threads<1||threads>64)return 2;
    omp_set_dynamic(0);omp_set_num_threads(threads);
    int actual=0;
    #pragma omp parallel
    {
        #pragma omp single
        actual=omp_get_num_threads();
    }
    assert(actual==threads);
    check();if(argc>1&&!strcmp(argv[1],"check"))return 0;
    int reps=argc>1?atoi(argv[1]):7;if(reps<1||reps>100)return 2;
    rng=argc>3?strtoull(argv[3],NULL,10):20261205;if(!rng)return 2;
    puts("rows,cols,round,slot,seconds");
    bench(262144,1,reps);bench(262144,2,reps);bench(262144,16,reps);bench(16384,64,reps);bench(1024,64,reps);bench_suite(reps);
    return 0;
}
