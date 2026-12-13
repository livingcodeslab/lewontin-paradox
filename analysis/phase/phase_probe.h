/* Add a read-only, record-local phase pilot to vc_count_tract.c.
   Coordinates increase along the target. GC is reverse-complement invariant.
   A block ends at an alignment break, indel, non-core base, masked X or
   ambiguous column. A sampled tract crossing a block boundary is censored. */
#include <inttypes.h>
#include <math.h>

typedef struct { int64_t x; signed char type; } PhaseSite;
static PhaseSite *psites;
static size_t pn,pcap;
static int64_t plen;
static uint64_t prng=UINT64_C(1729), pseed;
static unsigned preps=1;
static double pscale[2];
static uint64_t pattempt[2][2],pvalid[2][2];
/* Size-biased geometric tract around the focal site = one base + two
   independent geometric failure counts with success probability 1/m.
   Stratify by component and combine using f*m/sum(f*m) downstream. */
static uint64_t next64(void) {
    uint64_t v=(prng+=UINT64_C(0x9e3779b97f4a7c15));
    v=(v^(v>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    v=(v^(v>>27))*UINT64_C(0x94d049bb133111eb);
    return v^(v>>31);
}
static int64_t draw_side(int j) {
    double u=((next64()>>12)+0.5)*0x1p-52;
    return (int64_t)(log(u)*pscale[j]);
}
/* Sparse exact histogram of (component, passenger class, number of W/S,
   absolute GC contrast, W/S present on both sides, end comparison). */
typedef struct PhaseCell {
    int j,f,k,d,b,end;
    uint64_t count;
    struct PhaseCell *next;
} PhaseCell;
static PhaseCell *phash[65536];
static void phit(int j,int f,int k,int d,int b,int end) {
    unsigned a=(k*123457u+d*241u+j*19u+f*47u+b+((unsigned)(end+1))*1759u)&65535u;
    PhaseCell *c=phash[a];
    for(;c;c=c->next)
        if(c->k==k && c->d==d && c->j==j && c->f==f && c->b==b && c->end==end){c->count++;return;}
    c=malloc(sizeof(*c));
    if(!c){perror("phase histogram");exit(1);}
    *c=(PhaseCell){j,f,k,d,b,end,1,phash[a]}; phash[a]=c;
}
static void pinit(void){
    const char *r=getenv("PHASE_REPS"),*s=getenv("PHASE_SEED");
    if (r) preps=(unsigned)strtoul(r,NULL,10);
    if (s) prng=strtoull(s,NULL,10);
    if(!preps||preps>1000000){fprintf(stderr,"bad PHASE_REPS\n");exit(1);}
    pseed=prng;
    pscale[0]=1.0/log1p(-1.0/16.9); pscale[1]=1.0/log1p(-1.0/724.7);
}
static void pend(void){
    for(size_t i=0;i<pn;i++){
        if(psites[i].type<2)continue;
        int f=psites[i].type-2; /* 0=AT, 1=CG */
        int64_t x=psites[i].x;
        for(int j=0;j<2;j++)for(unsigned r=0;r<preps;r++){
            int64_t lo=x-draw_side(j), hi=x+draw_side(j);
            pattempt[j][f]++;
            if(lo<0 || hi>=plen)continue;
            pvalid[j][f]++;
            int k=0,delta=0,first=2,last=2;
            for(size_t a=i;a>0 && psites[a-1].x>=lo;a--){
                int t=psites[a-1].type; first=t;
                if(t<2){k++;delta+=t;}
            }
            int left=k;
            for(size_t a=i+1;a<pn && psites[a].x<=hi;a++){
                int t=psites[a].type; last=t;
                if(t<2){k++;delta+=t;}
            }
            /* Compare extreme heterozygotes with total GC among the same
               aligned bases. These are candidate windows, not sequenced events. */
            int side=left>0 && k>left, end=2;
            if(side && first<2 && first==last) {
                int rel=first*delta;
                end=(rel>0)-(rel<0);
            }
            phit(j,f,k,abs(delta),side,end);
        }
    }
    pn=0;plen=0;
}
static void px(char qb,char tb,int core){
    if(!core){if(plen)pend();return;}
    if(pn==pcap){
        pcap=pcap?pcap*2:64;
        psites=realloc(psites,pcap*sizeof(*psites));
        if(!psites){perror("phase sites");exit(1);}
    }
    const int q=(qb=='G'||qb=='C'),t=(tb=='G'||tb=='C');
    psites[pn++]=(PhaseSite){plen++, (signed char)(q==t?2+q:q-t)};
}
static void pequal(const char *q,const char *t,int64_t n,int64_t x,
                   const unsigned char *mask,int64_t nw,int64_t w){
    int64_t i=0;
    while(i<n){
        int64_t win=(x+i)/w, end=(win+1)*w-x;
        if(end>n)end=n;
        if(mask && (win<0||win>=nw||!mask[win])){
            if(plen)pend();
            i=end;
        } else {
            for(;i<end;i++){
                if(bidx(q[i])<0 || up(q[i])!=up(t[i])){if(plen)pend();}
                else plen++;
            }
        }
    }
}
static void pout(void){
    printf("phase_settings\t%" PRIu64 "\t%u\n",pseed,preps);
    for(int j=0;j<2;j++)for(int f=0;f<2;f++)
        printf("phase_qc\t%d\t%d\t%" PRIu64 "\t%" PRIu64 "\n",j,f,pattempt[j][f],pvalid[j][f]);
    for(size_t a=0;a<65536;a++){
        PhaseCell *c=phash[a];
        while(c){
            printf("phase_draw\t%d\t%d\t%d\t%d\t%d\t%d\t%" PRIu64 "\n",
                c->j,c->f,c->k,c->d,c->b,c->end,c->count);
            PhaseCell *old=c;c=c->next;free(old);
        }
    }
    free(psites);
}
