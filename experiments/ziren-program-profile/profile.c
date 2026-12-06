/* Independent public-program structure profiler. No witness or proof input. */
#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define P UINT32_C(2130706433)
#define W 40
#define S 4
#define B 16
#define M 12
#define G 5
#define TERNARY_PATTERNS UINT32_C(43046721) /* 3^16 */
typedef uint32_t F;
static void die(const char *message) { fprintf(stderr, "profile: %s\n", message); exit(1); }
static void require(int ok, const char *message) { if (!ok) die(message); }
static F sub(F a, F b) { return a >= b ? a-b : (F)((uint64_t)a+P-b); }
static F mul(F a, F b) { return (F)((uint64_t)a*b%P); }
static F inv(F a) {
    F r=1; uint32_t n=P-2;
    require(a != 0,"zero inverse");
    for (;n;n>>=1,a=mul(a,a)) if(n&1) r=mul(r,a);
    return r;
}
typedef struct { unsigned width, rank; F row[W][W]; unsigned char has[W]; } Rank;
static void insert(Rank *r, const F *v) {
    if(r->rank==r->width)return;
    F x[W]; memcpy(x,v,r->width*sizeof(F));
    for(unsigned i=0;i<r->width;i++){
        F a=x[i]; if(!a)continue;
        if(!r->has[i]){
            F s=inv(a); for(unsigned j=i;j<r->width;j++)r->row[i][j]=mul(x[j],s);
            r->has[i]=1; r->rank++;return;
        }
        if(a==1){for(unsigned j=i+1;j<r->width;j++)x[j]=sub(x[j],r->row[i][j]);}
        else{for(unsigned j=i+1;j<r->width;j++)x[j]=sub(x[j],mul(a,r->row[i][j]));}
        x[i]=0;
    }
}
static uint32_t le32(const unsigned char *a){return (uint32_t)a[0]|(uint32_t)a[1]<<8|(uint32_t)a[2]<<16|(uint32_t)a[3]<<24;}
static uint64_t le64(const unsigned char *a){return (uint64_t)le32(a)|((uint64_t)le32(a+4)<<32);}
static void read_exact(FILE *f,void *p,size_t n){require(fread(p,1,n,f)==n,"truncated input or read failure");}
static F gate(const F *r, unsigned g){switch(g){case 0:return r[3]+r[4]+r[5]+r[6];case 1:return r[3];case 2:return r[4];case 3:return r[5];default:return r[7]+r[8];}}
/* 0 = padding; 1..P = tagged canonical memory address; >P = unique dead output tag.
 * The latter provides a conservative alternative to aliasing unused outputs.
 * No assertion is made about arbitrary witness tables: any specialization must
 * validate the omitted values or use an independently established executor invariant. */
static uint64_t signature(F block[B][W],unsigned row,unsigned col,int conservative){
    F *v=block[row]+10*(col/3);
    if(!gate(v,0))return 0;
    if(conservative&&col%3==0&&!v[9])return (uint64_t)P+1+row*M+col;
    return (uint64_t)v[col%3]+1;
}
static unsigned period(const uint64_t v[B]){
    for(unsigned m=1;m<=B;m*=2){int ok=1;for(unsigned i=m;i<B;i++)if(v[i]!=v[i%m]){ok=0;break;}if(ok)return m;}
    return B;
}
typedef struct { uint64_t alias[M+1],linear[M+1],periods[5],pairs_grow; } MainStats;
typedef struct { unsigned dim; Rank rel; } Relations;
static Relations main_rel(F block[B][W],int conservative,MainStats *stats){
    uint64_t sig[M][B];
    Rank r={.width=M};
    for(unsigned c=0;c<M;c++){
        int empty=1;for(unsigned j=0;j<B;j++){sig[c][j]=signature(block,j,c,conservative);if(sig[c][j])empty=0;}
        F eq[M]={0}; eq[c]=1;
        if(empty){insert(&r,eq);continue;}
        int alias=-1;for(unsigned k=0;k<c;k++)if(!memcmp(sig[c],sig[k],sizeof sig[c])){alias=(int)k;break;}
        if(alias>=0){eq[alias]=P-1;insert(&r,eq);}
        else {unsigned m=period(sig[c]),log=0;while(m>1){m/=2;log++;}stats->periods[log]++;}
    }
    stats->alias[M-r.rank]++;
    for(unsigned s=0;s<S;s++){
        int a=1,b=1,live=0;
        for(unsigned j=0;j<B;j++){
            F *v=block[j]+10*s;if(!gate(v,0))continue;
            live=1;a&=v[3]==1;b&=v[4]==1;
        }
        if(live&&(a||b)){F eq[M]={0};eq[3*s]=1;eq[3*s+1]=P-1;eq[3*s+2]=a?P-1:1;insert(&r,eq);}
    }
    unsigned dim=M-r.rank;stats->linear[dim]++;
    Relations ans={.dim=dim,.rel=r};return ans;
}
/* Parent annihilator = intersection of child annihilators. For row spaces A,B,
 * dim(V_A+V_B) = M - (rank(A)+rank(B)-rank(A+B)). */
static unsigned joined_dim(const Relations *a,const Relations *b){
    Rank r=a->rel;for(unsigned i=0;i<M;i++)if(b->rel.has[i])insert(&r,b->rel.row[i]);
    return M-(a->rel.rank+b->rel.rank-r.rank);
}
typedef struct {uint64_t zero,constant,variable,unique_variable;unsigned char *seen;size_t size;} GateStats;
static void classify(GateStats *s,const F v[B],unsigned radix){
    int constant=1;uint32_t key=0;
    for(unsigned i=0;i<B;i++){require(v[i]<radix,"selector out of range");constant&=v[i]==v[0];key=key*radix+v[i];}
    if(constant){if(v[0])s->constant++;else s->zero++;return;}
    s->variable++;require(key/8<s->size,"pattern index out of range");unsigned char mask=(unsigned char)(1u<<(key%8));
    if(!(s->seen[key/8]&mask)){s->seen[key/8]|=mask;s->unique_variable++;}
}
static int valid_stage(const char *s){static const char *names[]={"normalize-min","normalize-median","normalize-max","compose-1","compose-3","shrink","wrap","selftest"};for(size_t i=0;i<sizeof(names)/sizeof(*names);i++)if(!strcmp(s,names[i]))return 1;return 0;}
static void arr(const uint64_t *p,unsigned n){putchar('[');for(unsigned i=0;i<n;i++)printf("%s%" PRIu64,i?",":"",p[i]);putchar(']');}
static void main_stats(const MainStats *s){printf("{\"alias_dimension_hist\":");arr(s->alias,M+1);printf(",\"linear_dimension_hist\":");arr(s->linear,M+1);printf(",\"representative_period_hist_1_2_4_8_16\":");arr(s->periods,5);printf(",\"first_join_rank_growth_pairs\":%" PRIu64 "}",s->pairs_grow);}
int main(int argc,char **argv){
    require(argc==3,"usage: profile PREP_FILE STAGE");require(valid_stage(argv[2]),"invalid stage label");
    FILE *f=fopen(argv[1],"rb");if(!f)die("cannot open input");
    unsigned char h[32];read_exact(f,h,sizeof h);require(!memcmp(h,"ZPREP001",8),"bad magic");
    uint32_t inner=le32(h+8),width=le32(h+12);uint64_t rows=le64(h+16),instr=le64(h+24);
    require((inner==1||inner==5)&&width==W,"invalid shape");require(rows<=UINT64_MAX/4&&instr<=4*rows,"invalid instruction count");
    /* Explicit padding in a committed matrix and the final virtual tail are distinct. */
    uint64_t blocks=rows/B+(rows%B!=0),ops[4]={0},div_dead=0,div_assert=0,dead_out=0;
    Rank prep={.width=W},selectors={.width=S*G};MainStats optimistic={0},conservative={0};
    Relations prev[2]={{0}};GateStats gates[G]={0};
    for(unsigned g=0;g<G;g++){gates[g].size=((g==4?TERNARY_PATTERNS:65536u)+7u)/8u;gates[g].seen=calloc(gates[g].size,1);require(gates[g].seen!=NULL,"allocation failed");}
    for(uint64_t b=0;b<blocks;b++){
        F a[B][W]={{0}};
        for(unsigned j=0;j<B&&b*B+j<rows;j++){
            unsigned char bytes[W*4];read_exact(f,bytes,sizeof bytes);
            for(unsigned k=0;k<W;k++){a[j][k]=le32(bytes+4*k);require(a[j][k]<P,"noncanonical field value");}
            F sel[S*G];
            for(unsigned s=0;s<S;s++){
                F *v=a[j]+10*s;int occupied=(b*B+j)*4+s<instr;
                if(!occupied){for(unsigned k=0;k<10;k++)require(!v[k],"nonzero padding");}
                else{
                    for(unsigned k=3;k<=8;k++)require(v[k]<=1,"nonboolean opcode flag");
                    require(gate(v,0)==1,"non-one-hot opcode");
                    require(v[7]==(F)(v[6]&&v[9]!=0)&&(!v[8]||v[6]),"inconsistent division flags");
                    for(unsigned k=0;k<4;k++)ops[k]+=v[k+3];
                    div_dead+=v[6]&&!gate(v,4);div_assert+=v[8];dead_out+=v[9]==0;
                }
                for(unsigned g=0;g<G;g++)sel[s*G+g]=gate(v,g);
            }
            insert(&prep,a[j]);insert(&selectors,sel);
        }
        for(unsigned s=0;s<S;s++)for(unsigned g=0;g<G;g++){F vals[B];for(unsigned j=0;j<B;j++)vals[j]=gate(a[j]+10*s,g);classify(&gates[g],vals,g==4?3:2);}
        Relations r[2]={main_rel(a,0,&optimistic),main_rel(a,1,&conservative)};
        if(b&1){if(joined_dim(&prev[0],&r[0])>(prev[0].dim>r[0].dim?prev[0].dim:r[0].dim))optimistic.pairs_grow++;if(joined_dim(&prev[1],&r[1])>(prev[1].dim>r[1].dim?prev[1].dim:r[1].dim))conservative.pairs_grow++;}
        else {prev[0]=r[0];prev[1]=r[1];}
    }
    require(fgetc(f)==EOF&&!ferror(f),"trailing bytes or input error");require(fclose(f)==0,"close failure");
    require(ops[0]+ops[1]+ops[2]+ops[3]==instr,"opcode total mismatch");
    printf("{\"schema\":\"ziren-public-alu-structure-v1\",\"stage\":\"%s\",\"chip\":\"%s\",\"committed_rows\":%" PRIu64 ",\"instructions\":%" PRIu64 ",\"blocks16\":%" PRIu64 ",\"main_width\":%u,\"prep_width\":%u,\"prep_rank\":%u,\"selector_rank\":%u,\"opcode_counts_add_sub_mul_div\":",argv[2],inner==1?"BaseAlu":"ExtAlu",rows,instr,blocks,inner*M,W,prep.rank,selectors.rank);
    arr(ops,4);printf(",\"division_assertions\":%" PRIu64 ",\"dead_divisions\":%" PRIu64 ",\"zero_multiplicity_outputs\":%" PRIu64 ",\"address_candidate\":",div_assert,div_dead,dead_out);main_stats(&optimistic);printf(",\"conservative_address_candidate\":");main_stats(&conservative);
    static const char *names[G]={"real","add","sub","mul","div"};printf(",\"selector_patterns\":{");for(unsigned g=0;g<G;g++){printf("%s\"%s\":{\"zero\":%" PRIu64 ",\"constant_nonzero\":%" PRIu64 ",\"variable\":%" PRIu64 ",\"unique_variable\":%" PRIu64 "}",g?",":"",names[g],gates[g].zero,gates[g].constant,gates[g].variable,gates[g].unique_variable);free(gates[g].seen);}puts("}}");return 0;
}
