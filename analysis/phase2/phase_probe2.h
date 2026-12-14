/* Read-only local-phase exposure probe for vc_count_tract.c.
 * Coordinates increase along the target. GC is reverse-complement invariant.
 * A block ends at an alignment break, indel, non-core base, masked X or
 * ambiguous column. A sampled tract crossing one is censored.
 *
 * For every heterozygous focal variant this estimates the distribution of
 * GC contrast over covering tracts, relative to the query for GC-conserving
 * variants and relative to the local W allele for W/S variants. Three
 * response functions are accumulated: linear D, sign(D), and the simple
 * parameter-free saturation D/(1+|D|). No molecular energy is fitted.
 */
#include <inttypes.h>
#include <math.h>

#define NP 3                 /* 16.9, 724.7, 20.6 bp geometric components */
#define NM 4                 /* human, short-only, long-shift, mean-only */
#define NH 20                /* histogram bins on [0,1] or [0,2] */
#define LINMAX 2.0

static const double pmean[NP] = {16.9, 724.7, 20.6};
static double mw[NM][NP];
static const char *mname[NM] = {"human_2comp","short_only","long_shift","mean_only"};
static int preps = 8, null_block = 20, edge_bp = 0;
static int64_t block_size = 5000000;
static uint64_t prng = 1729, nrng = 1729, pseed;

typedef struct { int64_t x; signed char type; uint64_t block; } PSite;
static PSite *psites;
static size_t pn, pcap;
static int64_t plen;
static void pend(void);

typedef struct {
    long n_complete;
    double sumB, sumAbs, sumB2;
    double sat_sumB, sat_sumAbs, sat_sumB2;
    long sign_hist[NH], sat_hist[NH];
    long bw_pos, bw_neg, bw_zero;
    long lin_all_n, lin_complete_n;
    double lin_all_sumB, lin_all_sumAbs, lin_all_sumB2;
    double lin_complete_sumB, lin_complete_sumAbs, lin_complete_sumB2;
    long lin_all_hist[NH], lin_complete_hist[NH];
    long blw_pos, blw_neg, blw_zero;
} MStat;
typedef struct { long n_sites; MStat m[NM]; } CatStat;
typedef struct Block {
    uint64_t key;
    char *name;
    int64_t start, end;
    CatStat obs[3], nullst[3]; /* AT, CG, W/S */
    /* First 16 draws, present only for convergence runs with preps > 16.
       They use the same sites and first-16 tract spans as the full run. */
    CatStat *early, *earlynull;
    struct Block *next;
} Block;
static Block *blocks[65536];
static uint64_t qc_attempt[NP][3], qc_valid[NP][3];

static uint64_t next64(uint64_t *state) {
    uint64_t v=(*state+=UINT64_C(0x9e3779b97f4a7c15));
    v=(v^(v>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    v=(v^(v>>27))*UINT64_C(0x94d049bb133111eb);
    return v^(v>>31);
}
static uint64_t hash_name(const char *s) {
    uint64_t h=UINT64_C(1469598103934665603);
    while(*s){ h^=(unsigned char)*s++; h*=UINT64_C(1099511628211); }
    return h;
}
static uint64_t block_key(const char *name, int64_t pos) {
    uint64_t bucket=(uint64_t)(pos/block_size);
    return hash_name(name) ^ (bucket*UINT64_C(0x9e3779b97f4a7c15));
}
static int cat_of(signed char type) { return type>=2 ? type-2 : 2; }
static int orient_of(signed char type) { return type<2 ? -type : 1; }
static Block *get_block(uint64_t key, const char *name, int64_t pos) {
    unsigned b=key&65535;
    for(Block *p=blocks[b];p;p=p->next)
        if(p->key==key && p->start==(pos/block_size)*block_size &&
           strcmp(p->name,name)==0) return p;
    Block *p=calloc(1,sizeof(*p));
    if(!p){perror("phase2 block");exit(1);}
    p->key=key; p->name=strdup(name);
    p->start=(pos/block_size)*block_size; p->end=p->start+block_size;
    if(preps>16) {
        p->early=calloc(3,sizeof(*p->early));
        p->earlynull=calloc(3,sizeof(*p->earlynull));
        if(!p->early || !p->earlynull){perror("phase early");exit(1);}
    }
    p->next=blocks[b]; blocks[b]=p;
    return p;
}
static int hist_index(double x, double maxv) {
    int k=(int)(fabs(x)/maxv*NH);
    return k<0?0:k>=NH?NH-1:k;
}
static void add_sign(MStat *s, int cat, int orient, double B, double B2,
                     double sat, double sat2) {
    s->n_complete++;
    s->sumB += orient*B; s->sumAbs += fabs(B); s->sumB2 += B2;
    s->sat_sumB += orient*sat; s->sat_sumAbs += fabs(sat); s->sat_sumB2 += sat2;
    s->sign_hist[hist_index(B,1.0)]++;
    s->sat_hist[hist_index(sat,1.0)]++;
    if(cat==2) {
        double w=orient*B;
        if(w>0)s->bw_pos++; else if(w<0)s->bw_neg++; else s->bw_zero++;
    }
}
static void add_lin(MStat *s, int cat, int orient, double B, int complete) {
    if(complete) {
        s->lin_complete_n++;
        s->lin_complete_sumB += orient*B;
        s->lin_complete_sumAbs += fabs(B);
        s->lin_complete_sumB2 += B*B;
        s->lin_complete_hist[hist_index(B,LINMAX)]++;
    }
    s->lin_all_n++;
    s->lin_all_sumB += orient*B;
    s->lin_all_sumAbs += fabs(B);
    s->lin_all_sumB2 += B*B;
    s->lin_all_hist[hist_index(B,LINMAX)]++;
    if(cat==2) {
        double w=orient*B;
        if(w>0)s->blw_pos++; else if(w<0)s->blw_neg++; else s->blw_zero++;
    }
}
static double crossprod(double sum, double sumsq, int n) {
    return (sum*sum-sumsq)/(n*(n-1));
}
static void linear_arrays(const signed char *sgn, double **f, double **b) {
    if(!pn) return;
    for(int j=0;j<NP;j++) {
        double lam=-log1p(-1.0/pmean[j]);
        f[j][pn-1]=sgn[pn-1];
        for(size_t ii=pn-1;ii-- > 0;) {
            double d=exp(-lam*(double)(psites[ii+1].x-psites[ii].x));
            f[j][ii]=sgn[ii]+d*f[j][ii+1];
        }
        b[j][0]=sgn[0];
        for(size_t ii=1;ii<pn;ii++) {
            double d=exp(-lam*(double)(psites[ii].x-psites[ii-1].x));
            b[j][ii]=sgn[ii]+d*b[j][ii-1];
        }
    }
}
static double linear_at(int i, signed char s, double *const *f,
                        double *const *b, int m) {
    double v=0;
    for(int j=0;j<NP;j++) if(mw[m][j]>0)
        v += mw[m][j]*(f[j][i]+b[j][i]-s);
    return v;
}

static void pinit(void) {
    const char *r=getenv("PHASE_REPS"), *s=getenv("PHASE_SEED");
    const char *nb=getenv("PHASE_NULL_BLOCK"), *bs=getenv("PHASE_BLOCK_SIZE");
    const char *ed=getenv("PHASE_EDGE_BP");
    if(r) preps=atoi(r);
    if(s) prng=strtoull(s,NULL,10);
    if(nb) null_block=atoi(nb);
    if(bs) block_size=atoll(bs);
    if(ed) edge_bp=atoi(ed);
    if(preps<2 || preps>64 || null_block<2 || block_size<100000 || edge_bp<0) {
        fprintf(stderr,"bad phase parameters\n"); exit(1);
    }
    pseed=prng; nrng=prng ^ UINT64_C(0xd1b54a32d192ed03);
    double raw[NM][NP] = {
        {.99475*16.9, .00525*724.7, 0},
        {1,0,0},
        {.98*16.9,.02*724.7,0},
        {0,0,1}
    };
    for(int m=0;m<NM;m++) {
        double z=0; for(int j=0;j<NP;j++) z+=raw[m][j];
        for(int j=0;j<NP;j++) mw[m][j]=raw[m][j]/z;
    }
}

static void px(char qb,char tb,int core,const char *tname,int64_t tpos) {
    if(!core){ if(plen) pend(); return; }
    if(pn==pcap) {
        pcap=pcap?pcap*2:64;
        psites=realloc(psites,pcap*sizeof(*psites));
        if(!psites){perror("phase sites");exit(1);}
    }
    int q=(qb=='G'||qb=='C'), t=(tb=='G'||tb=='C');
    signed char type = q==t ? 2+q : q-t;
    psites[pn++]=(PSite){plen++,type,block_key(tname,tpos)};
    get_block(psites[pn-1].block,tname,tpos);
}
static void pequal(const char *q,const char *t,int64_t n,int64_t x,
                   const unsigned char *mask,int64_t nw,int64_t w) {
    int64_t i=0;
    while(i<n) {
        int64_t win=(x+i)/w, end=(win+1)*w-x;
        if(end>n)end=n;
        if(mask && (win<0||win>=nw||!mask[win])) { if(plen)pend(); i=end; }
        else {
            for(;i<end;i++) {
                if(bidx(q[i])<0 || up(q[i])!=up(t[i])){ if(plen)pend(); }
                else plen++;
            }
        }
    }
}

static double *fa[NP], *ba[NP], *fn[NP], *bn[NP];
static signed char *null_sign;
static unsigned char *complete_mask;

static void pend(void) {
    /* Even a match-only run ends at a gap, mask or record boundary. */
    if(!pn) { plen=0; return; }
    null_sign=calloc(pn,1);
    complete_mask=calloc(pn,1);
    if(!null_sign || !complete_mask){perror("phase scratch");exit(1);}
    for(size_t i=0;i<pn;i++) if(psites[i].type<2) null_sign[i]=psites[i].type;
    /* Preserve the number of each W/S orientation in local groups of
       consecutive W/S variants within a genomic block, while destroying
       its arrangement among flanking variants. */
    size_t *widx=malloc(pn*sizeof(*widx));
    if(!widx){perror("phase index");exit(1);}
    /* Retain the permutation of site identities, including equal signs.
       For each W/S focal, swap its original label back into place and
       move the displaced label to the corresponding destination. This
       conditions on the focal while preserving the block multiset. */
    size_t *source=malloc(pn*sizeof(*source)), *dest=malloc(pn*sizeof(*dest));
    if(!source || !dest){perror("phase permutation");exit(1);}
    for(size_t i=0;i<pn;i++) source[i]=i;
    size_t nw=0;
    for(size_t i=0;i<pn;i++) if(psites[i].type<2) widx[nw++]=i;
    for(size_t st=0; st<nw;) {
        size_t en=st+1;
        while(en<nw && en-st<(size_t)null_block &&
              psites[widx[en]].block==psites[widx[st]].block) en++;
        for(size_t k=en-st;k>1;k--) {
            size_t a=st+(size_t)(next64(&nrng)%k);
            size_t ia=widx[st+k-1], ib=widx[a];
            size_t z=source[ia]; source[ia]=source[ib]; source[ib]=z;
            signed char tmp=null_sign[ia]; null_sign[ia]=null_sign[ib]; null_sign[ib]=tmp;
        }
        st=en;
    }
    for(size_t i=0;i<pn;i++) dest[source[i]]=i;
    free(source);
    free(widx);
    for(int j=0;j<NP;j++) {
        fa[j]=malloc(pn*sizeof(double)); ba[j]=malloc(pn*sizeof(double));
        fn[j]=malloc(pn*sizeof(double)); bn[j]=malloc(pn*sizeof(double));
        if(!fa[j]||!ba[j]||!fn[j]||!bn[j]){perror("phase linear");exit(1);}
    }
    signed char *obs_sign=malloc(pn), *nul_sign=malloc(pn);
    if(!obs_sign||!nul_sign){perror("phase signs");exit(1);}
    for(size_t i=0;i<pn;i++) {
        obs_sign[i]=psites[i].type<2?psites[i].type:0;
        nul_sign[i]=psites[i].type<2?null_sign[i]:0;
    }
    linear_arrays(obs_sign,fa,ba);
    linear_arrays(nul_sign,fn,bn);

    for(size_t i=0;i<pn;i++) {
        PSite *site=&psites[i];
        int cat=cat_of(site->type), orient=orient_of(site->type);
        int correction=cat==2 ? site->type-null_sign[i] : 0;
        int64_t moved_x=psites[dest[i]].x;
        Block *bl=NULL;
        for(Block *p=blocks[site->block&65535];p;p=p->next)
            if(p->key==site->block){bl=p;break;}
        if(!bl){fprintf(stderr,"missing phase block\n");exit(1);}
        bl->obs[cat].n_sites++; bl->nullst[cat].n_sites++;
        int nv[NP]={0}, nev[NP]={0};
        int early_reps=preps>16?16:preps;
        double ss[NP]={0}, ss2[NP]={0}, sd[NP]={0}, sd2[NP]={0};
        double sa[NP]={0}, sa2[NP]={0};
        double ss_n[NP]={0}, ss2_n[NP]={0}, sa_n[NP]={0}, sa2_n[NP]={0};
        double se[NP]={0}, se2[NP]={0}, sae[NP]={0}, sae2[NP]={0};
        double se_n[NP]={0}, se2_n[NP]={0}, sae_n[NP]={0}, sae2_n[NP]={0};
        for(int j=0;j<NP;j++) {
            for(int r=0;r<preps;r++) {
                int64_t lo=site->x-(int64_t)(log(((next64(&prng)>>12)+0.5)*0x1p-52)/
                                                log1p(-1.0/pmean[j]));
                int64_t hi=site->x+(int64_t)(log(((next64(&prng)>>12)+0.5)*0x1p-52)/
                                                log1p(-1.0/pmean[j]));
                qc_attempt[j][cat]++;
                if(lo<0 || hi>=plen) continue;
                qc_valid[j][cat]++;
                int D=0,Dn=0;
                for(size_t a=i;a>0 && psites[a-1].x>=lo;a--) {
                    if(psites[a-1].type<2){D+=psites[a-1].type;Dn+=null_sign[a-1];}
                }
                for(size_t a=i;a<pn && psites[a].x<=hi;a++) {
                    if(psites[a].type<2){
                        D+=psites[a].type;
                        Dn+=null_sign[a];
                    }
                }
                /* The focal is always covered. The two corrections cancel
                   when the moved copy is also inside this tract. */
                if(moved_x<lo || moved_x>hi) Dn+=correction;
                nv[j]++;
                int sg=(D>0)-(D<0), sn=(Dn>0)-(Dn<0);
                double sat=D/(1.0+abs(D)), satn=Dn/(1.0+abs(Dn));
                ss[j]+=sg; ss2[j]+=sg*sg; sa[j]+=sat; sa2[j]+=sat*sat; sd[j]+=D; sd2[j]+=D*D;
                ss_n[j]+=sn; ss2_n[j]+=sn*sn; sa_n[j]+=satn; sa2_n[j]+=satn*satn;
                if(preps>16 && r<early_reps) {
                    nev[j]++;
                    se[j]+=sg; se2[j]+=sg*sg; sae[j]+=sat; sae2[j]+=sat*sat;
                    se_n[j]+=sn; se2_n[j]+=sn*sn; sae_n[j]+=satn; sae2_n[j]+=satn*satn;
                }
            }
        }
        unsigned mask=0;
        for(int m=0;m<NM;m++) {
            int ok=1;
            for(int j=0;j<NP;j++) if(mw[m][j]>0 &&
                (nv[j]<2 || (preps>16 && nev[j]<2))) ok=0;
            if(!ok) continue;
            mask |= 1u<<m;
            double B=0,B2=0,S=0,S2=0,Bn=0,Bn2=0,Sn=0,Sn2=0;
            for(int j=0;j<NP;j++) if(mw[m][j]>0) {
                double w=mw[m][j], mj=ss[j]/nv[j], mn=ss_n[j]/nv[j];
                B += w*mj; Bn += w*mn;
                B2 += w*w*crossprod(ss[j],ss2[j],nv[j]);
                Bn2 += w*w*crossprod(ss_n[j],ss2_n[j],nv[j]);
                double aj=sa[j]/nv[j], an=sa_n[j]/nv[j];
                S += w*aj; Sn += w*an;
                S2 += w*w*crossprod(sa[j],sa2[j],nv[j]);
                Sn2 += w*w*crossprod(sa_n[j],sa2_n[j],nv[j]);
                for(int k=j+1;k<NP;k++) if(mw[m][k]>0) {
                    double wk=mw[m][k];
                    B2 += 2*w*wk*mj*(ss[k]/nv[k]);
                    Bn2 += 2*w*wk*mn*(ss_n[k]/nv[k]);
                    S2 += 2*w*wk*aj*(sa[k]/nv[k]);
                    Sn2 += 2*w*wk*an*(sa_n[k]/nv[k]);
                }
            }
            add_sign(&bl->obs[cat].m[m],cat,orient,B,B2,S,S2);
            add_sign(&bl->nullst[cat].m[m],cat,orient,Bn,Bn2,Sn,Sn2);
            if(bl->early) {
                int early_ok=1;
                for(int j=0;j<NP;j++) if(mw[m][j]>0 && nev[j]<2)
                    early_ok=0;
                if(!early_ok) continue;
                double BE=0,BE2=0,SE=0,SE2=0,BEn=0,BEn2=0,SEn=0,SEn2=0;
                for(int j=0;j<NP;j++) if(mw[m][j]>0) {
                    double w=mw[m][j], mj=se[j]/nev[j], mn=se_n[j]/nev[j];
                    BE += w*mj; BEn += w*mn;
                    BE2 += w*w*crossprod(se[j],se2[j],nev[j]);
                    BEn2 += w*w*crossprod(se_n[j],se2_n[j],nev[j]);
                    double aj=sae[j]/nev[j], an=sae_n[j]/nev[j];
                    SE += w*aj; SEn += w*an;
                    SE2 += w*w*crossprod(sae[j],sae2[j],nev[j]);
                    SEn2 += w*w*crossprod(sae_n[j],sae2_n[j],nev[j]);
                    for(int k=j+1;k<NP;k++) if(mw[m][k]>0) {
                        double wk=mw[m][k];
                        BE2 += 2*w*wk*mj*(se[k]/nev[k]);
                        BEn2 += 2*w*wk*mn*(se_n[k]/nev[k]);
                        SE2 += 2*w*wk*aj*(sae[k]/nev[k]);
                        SEn2 += 2*w*wk*an*(sae_n[k]/nev[k]);
                    }
                }
                add_sign(&bl->early[cat].m[m],cat,orient,BE,BE2,SE,SE2);
                add_sign(&bl->earlynull[cat].m[m],cat,orient,BEn,BEn2,SEn,SEn2);
            }
        }
        if(bl->early) bl->early[cat].n_sites++;
        if(bl->early) bl->earlynull[cat].n_sites++;
        complete_mask[i]=mask;
        if(plen>=2*edge_bp && site->x>=edge_bp && site->x<=plen-1-edge_bp) {
            signed char so=obs_sign[i], sn=nul_sign[i];
            for(int m=0;m<NM;m++) {
                double L=linear_at(i,so,fa,ba,m), Ln=linear_at(i,sn,fn,bn,m);
                if(correction) {
                    double d=fabs((double)(site->x-moved_x)), kd=0;
                    for(int j=0;j<NP;j++) if(mw[m][j]>0)
                        kd+=mw[m][j]*exp(d*log1p(-1.0/pmean[j]));
                    Ln+=correction*(1.0-kd);
                }
                add_lin(&bl->obs[cat].m[m],cat,orient,L,mask&(1u<<m));
                add_lin(&bl->nullst[cat].m[m],cat,orient,Ln,mask&(1u<<m));
            }
        }
    }
    free(dest);
    free(obs_sign); free(nul_sign); free(null_sign); free(complete_mask);
    for(int j=0;j<NP;j++){free(fa[j]);free(ba[j]);free(fn[j]);free(bn[j]);}
    pn=0; plen=0;
}

static void print_hist(const long *h) {
    for(int k=0;k<NH;k++) printf("%s%ld",k?",":"",h[k]);
}
static void emit_stat(const char *prefix, const char *name,
                      int64_t start, int64_t end, int cat, int m,
                      CatStat *cs) {
    MStat *s=&cs->m[m];
    printf("%s\t%s\t%" PRId64 "\t%" PRId64 "\t%d\t%s\t%ld\t%ld\t",
           prefix,name,start,end,cat,mname[m],cs->n_sites,s->n_complete);
    printf("%.12g\t%.12g\t%.12g\t",s->sumB,s->sumAbs,s->sumB2); print_hist(s->sign_hist);
    printf("\t%.12g\t%.12g\t%.12g\t",s->sat_sumB,s->sat_sumAbs,s->sat_sumB2); print_hist(s->sat_hist);
    printf("\t%ld\t%ld\t%ld\t%ld\t%.12g\t%.12g\t%.12g\t",
           s->bw_pos,s->bw_neg,s->bw_zero,s->lin_all_n,
           s->lin_all_sumB,s->lin_all_sumAbs,s->lin_all_sumB2); print_hist(s->lin_all_hist);
    printf("\t%ld\t%.12g\t%.12g\t%.12g\t",s->lin_complete_n,
           s->lin_complete_sumB,s->lin_complete_sumAbs,s->lin_complete_sumB2); print_hist(s->lin_complete_hist);
    printf("\t%ld\t%ld\t%ld\n",s->blw_pos,s->blw_neg,s->blw_zero);
}
static void emit(const char *prefix, Block *b, int cat, int m, int isnull) {
    emit_stat(prefix,b->name,b->start,b->end,cat,m,
              isnull?&b->nullst[cat]:&b->obs[cat]);
}
static void emit_early(const char *prefix, Block *b, int cat, int m,
                       int isnull) {
    emit_stat(prefix,b->name,b->start,b->end,cat,m,
              isnull?&b->earlynull[cat]:&b->early[cat]);
}
static void pout(void) {
    printf("phase_settings2\t%" PRIu64 "\t%d\t%d\t%d\t%" PRId64 "\n",
           pseed,preps,null_block,edge_bp,block_size);
    for(int j=0;j<NP;j++) for(int c=0;c<3;c++)
        printf("phase_qc2\t%d\t%d\t%" PRIu64 "\t%" PRIu64 "\n",
               j,c,qc_attempt[j][c],qc_valid[j][c]);
    for(size_t b=0;b<65536;b++) for(Block *p=blocks[b];p;p=p->next)
        for(int cat=0;cat<3;cat++) for(int m=0;m<NM;m++) {
            emit("phase_block",p,cat,m,0);
            emit("phase_block_null",p,cat,m,1);
            if(p->early) {
                emit_early("phase_block_early",p,cat,m,0);
                emit_early("phase_block_early_null",p,cat,m,1);
            }
        }
    free(psites);
}
