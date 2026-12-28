#include <bits/stdc++.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
using namespace std;
// Stage 4 rescaled discrete WF: focal four-nucleotide site plus kmax=0,1,2
// neighboring W/S polymorphisms.  State h=(b,mask): focal base b in {A,T,G,C},
// neighbor bit mask (bit0=left neighbor S/W, bit1=right neighbor S/W).
// Copying: with event probability u, a covered mask C is drawn (none,left,
// right,both) with weights w0,wL,wR,wB, then ordered donor/recipient pair (a,r)
// replaces recipient covered alleles by donor covered alleles with probability
// 1/2 + delta*sgn(S_C(a)-S_C(r)), retaining uncovered recipient alleles. The
// unbiased half replacement flux is retained; no frequency clipping is used.
// Recombination uses the physical crossing-over probability r_phys(d) only
// (coverage masks already encode tract uncoupling). Mutation: focal JC mu/3,
// neighbor symmetric S/W flip a=2mu/3.
static void copy_event_mask(const array<double,16>& f, int kmax, int cmask,
                            double delta, array<double,16>& M){
    // Exact expected haplotype distribution after one covered-mask copy event:
    // ordered donor/recipient pair replaces recipient covered alleles with
    // donor covered alleles with probability 1/2 + delta*sgn(score diff),
    // otherwise recipient unchanged. Includes unbiased half flux; nonnegative
    // for 0<=delta<=1/2 and sum_h M_h=1.
    int NB=1<<kmax, K=4*NB, ns=kmax+2;
    cmask = cmask & (NB-1); int umask = (NB-1)^cmask;
    double Xcov[16]={0}; double cond[4][5]={{0}};
    for(int b=0;b<4;b++) for(int m=0;m<NB;m++){
        double pr=f[b*NB+m]; int ukey=b*NB+(m&cmask); int v=m&umask;
        int sc=(b>=2?1:0)+__builtin_popcount((unsigned)(m&cmask));
        Xcov[ukey]+=pr; cond[v][sc]+=pr;
    }
    double Xunc[4]={0}, tot[5]={0};
    for(int v=0;v<NB;v++) for(int s=0;s<ns;s++){ Xunc[v]+=cond[v][s]; tot[s]+=cond[v][s]; }
    double phi[5]={0};
    for(int s=0;s<ns;s++){
        double below=0,above=0;
        for(int t=0;t<s;t++) below+=tot[t];
        for(int t=s+1;t<ns;t++) above+=tot[t];
        phi[s]=below-above;
    }
    M.fill(0.0);
    for(int b=0;b<4;b++) for(int m=0;m<NB;m++){
        int h=b*NB+m; int ukey=b*NB+(m&cmask); int v=m&umask;
        int sc=(b>=2?1:0)+__builtin_popcount((unsigned)(m&cmask));
        double Q=0;
        for(int s0=0;s0<ns;s0++){
            if(sc>s0) Q+=cond[v][s0]; else if(sc<s0) Q-=cond[v][s0];
        }
        double gain=Xcov[ukey]*(0.5*Xunc[v] + delta*Q);
        double retain=f[h]*(0.5 + delta*phi[sc]);
        M[h]=gain+retain;
    }
}

int main(int argc,char**argv){
    int kmax=atoi(argv[1]); // 0,1,2
    int phase_project=atoi(argv[2]);
    long long M=atoll(argv[3]);
    double mu=atof(argv[4]), u=atof(argv[5]), delta=atof(argv[6]), r=atof(argv[7]);
    int R=atoi(argv[8]); double Tgen=atof(argv[9]); unsigned long long seed=strtoull(argv[10],nullptr,10);
    double burnfrac=argc>11?atof(argv[11]):0.2;
    bool allow_skip=(argc>12?atoi(argv[12]):1)!=0;
    bool print_raw=(argc>13?atoi(argv[13]):0)!=0;
    double wmask[4]={1.0,0.0,0.0,0.0};
    if(argc>17){ wmask[0]=atof(argv[14]); wmask[1]=atof(argv[15]); wmask[2]=atof(argv[16]); wmask[3]=atof(argv[17]); }
    int nbits=kmax; int NB=1<<nbits; int K=4*NB; int ns=kmax+2;
    const double a=2.0*mu/3.0;
    auto idx=[&](int b,int mask){return b*NB+mask;};
    auto score_of=[&](int h){ int b=h/NB, m=h%NB; return (b>=2?1:0)+__builtin_popcount((unsigned)m); };
    auto splitmix64=[](uint64_t x){
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    };
    // neighbor mutation probabilities
    double Tn[4][4]={};
    for(int m=0;m<NB;m++) for(int mp=0;mp<NB;mp++){
        int diff=__builtin_popcount((unsigned)(m^mp));
        double p=pow(a,diff)*pow(1.0-a,nbits-diff);
        Tn[m][mp]=p;
    }
    auto project_phase=[&](const array<double,16>& f, array<double,16>& out){
        double xb[4]={0,0,0,0}, q[2]={0,0};
        for(int b=0;b<4;b++) for(int m=0;m<NB;m++) xb[b]+=f[idx(b,m)];
        for(int j=0;j<nbits;j++) for(int b=0;b<4;b++) for(int m=0;m<NB;m++) if(m&(1<<j)) q[j]+=f[idx(b,m)];
        out.fill(0.0);
        for(int b=0;b<4;b++) for(int m=0;m<NB;m++){
            double p=1.0; for(int j=0;j<nbits;j++) p *= (m&(1<<j)) ? q[j] : (1.0-q[j]);
            out[idx(b,m)] = xb[b]*p;
        }
    };
    auto map_step=[&](const array<double,16>& f, array<double,16>& out){
        array<double,16> g{},g2{},g3{};
        // exact coverage-dependent joint copying event mixture (no clipping)
        array<double,16> Etot{},Mtmp{};
        Etot.fill(0.0);
        for(int cmask=0;cmask<NB;cmask++){
            double wc=wmask[cmask]; if(wc==0.0) continue;
            copy_event_mask(f,kmax,cmask,delta,Mtmp);
            for(int hh=0;hh<K;hh++) Etot[hh]+=wc*Mtmp[hh];
        }
        double tot=0;
        for(int h=0;h<K;h++){
            g[h]=(1.0-u)*f[h] + u*Etot[h];
            tot+=g[h];
        }
        for(int h=0;h<K;h++) g[h]/=max(tot,1e-300);
        // focal JC mutation
        double c4=1.0-4.0*mu/3.0, mm=mu/3.0;
        for(int m=0;m<NB;m++){
            double cm=0; for(int b=0;b<4;b++) cm+=g[idx(b,m)];
            for(int b=0;b<4;b++) g2[idx(b,m)] = c4*g[idx(b,m)]+mm*cm;
        }
        // neighbor symmetric mutation (independent flips per neighbor)
        for(int b=0;b<4;b++) for(int mp=0;mp<NB;mp++){
            double z=0; for(int m=0;m<NB;m++) z += g2[idx(b,m)]*Tn[m][mp];
            g3[idx(b,mp)]=z;
        }
        // recombination/uncoupling by interval breaks
        if(kmax==0 || r<=0.0){
            for(int h=0;h<K;h++) out[h]=g3[h];
        } else {
            double xb[4]={0,0,0,0}, q[2]={0,0};
            for(int b=0;b<4;b++) for(int m=0;m<NB;m++) xb[b]+=g3[idx(b,m)];
            for(int j=0;j<nbits;j++) for(int b=0;b<4;b++) for(int m=0;m<NB;m++) if(m&(1<<j)) q[j]+=g3[idx(b,m)];
            for(int j=0;j<nbits;j++) q[j]=max(0.0,min(1.0,q[j]));
            if(kmax==1){
                double q1=q[0];
                for(int b=0;b<4;b++) for(int m=0;m<2;m++){
                    double prod=xb[b]*((m&1)?q1:(1.0-q1));
                    out[idx(b,m)] = (1.0-r)*g3[idx(b,m)] + r*prod;
                }
            } else {
                double q1=q[0], q2=q[1];
                double Pr=(1.0-r)*(1.0-r), Pboth=r*r, Pone=r*(1.0-r);
                for(int h=0;h<K;h++) out[h]=Pr*g3[h];
                // left neighbor (bit0) decoupled: Bern(q1) * joint(b,y2)
                for(int b=0;b<4;b++) for(int y2=0;y2<2;y2++){
                    double joint=0; for(int y1=0;y1<2;y1++) joint+=g3[idx(b,y1|(y2<<1))];
                    for(int y1=0;y1<2;y1++){
                        double p1=(y1?q1:1.0-q1);
                        out[idx(b,y1|(y2<<1))] += Pone*p1*joint;
                    }
                }
                // right neighbor (bit1) decoupled: joint(b,y1) * Bern(q2)
                for(int b=0;b<4;b++) for(int y1=0;y1<2;y1++){
                    double joint=0; for(int y2=0;y2<2;y2++) joint+=g3[idx(b,y1|(y2<<1))];
                    for(int y2=0;y2<2;y2++){
                        double p2=(y2?q2:1.0-q2);
                        out[idx(b,y1|(y2<<1))] += Pone*p2*joint;
                    }
                }
                // both breaks: independent site marginals
                for(int b=0;b<4;b++) for(int y1=0;y1<2;y1++) for(int y2=0;y2<2;y2++){
                    double p1=(y1?q1:1.0-q1), p2=(y2?q2:1.0-q2);
                    out[idx(b,y1|(y2<<1))] += Pboth*xb[b]*p1*p2;
                }
            }
        }
        double z=0; for(int h=0;h<K;h++) z+=out[h];
        for(int h=0;h<K;h++) out[h]/=max(z,1e-300);
    };
    auto sample_counts=[&](gsl_rng* rng, const array<double,16>& p, array<long long,16>& cnt){
        long long rem=M; double used=0; cnt.fill(0);
        for(int h=0;h<K-1;h++){
            double pk=p[h]/max(1e-300,1.0-used); pk=min(1.0,max(0.0,pk));
            long long d=(long long)gsl_ran_binomial(rng,pk,(unsigned int)rem);
            if(d<0) d=0; if(d>rem) d=rem;
            cnt[h]=d; rem-=d; used+=p[h];
        }
        cnt[K-1]=rem;
    };
    // deterministic equilibrium initialization
    array<double,16> f_eq{}; f_eq.fill(0.0);
    for(int h=0;h<K;h++) f_eq[h]=1.0/K;
    {
        array<double,16> nxt{};
        for(int it=0; it<200000; it++){
            map_step(f_eq,nxt);
            if(phase_project) project_phase(nxt,nxt);
            double md=0; for(int h=0;h<K;h++) md=max(md,fabs(nxt[h]-f_eq[h]));
            f_eq=nxt;
            if(md<1e-13) break;
        }
        double z=0; for(int h=0;h<K;h++) z+=f_eq[h];
        for(int h=0;h<K;h++) f_eq[h]/=z;
    }
    vector<double> rT(R),rH(R),rQ(R),rMism(R),rAbsD(R),rD2(R),rPhCov(R),rPhCor(R),rPhCov2(R),rPhCor2(R),rNbrCor(R),rQn(R),rPS(R),rCovMism(R),rAbsDcov(R),rD2cov(R);
    #pragma omp parallel for schedule(dynamic)
    for(int rep=0;rep<R;rep++){
        gsl_rng* rng=gsl_rng_alloc(gsl_rng_mt19937);
        gsl_rng_set(rng,(unsigned long)splitmix64(seed ^ (0x9e3779b97f4a7c15ULL*(unsigned long long)(rep+1))));
        array<long long,16> cnt{}; array<double,16> f{}, out{};
        auto ud=[&](){ return gsl_rng_uniform(rng); };
        auto udpos=[&](){ return gsl_rng_uniform_pos(rng); };
        long long rem=M; double used=0;
        for(int h=0;h<K-1;h++){
            double pk=f_eq[h]/max(1e-300,1.0-used); pk=min(1.0,max(0.0,pk));
            long long d=(long long)gsl_ran_binomial(rng,pk,(unsigned int)rem);
            if(d<0) d=0; if(d>rem) d=rem;
            cnt[h]=d; rem-=d; used+=f_eq[h];
        }
        cnt[K-1]=rem;
        for(int h=0;h<K;h++) f[h]=(double)cnt[h]/M;
        if(phase_project) project_phase(f,f);
        double t=0, burn=burnfrac*Tgen, tacc=0;
        double accT=0,accH=0,accQ=0,accMism=0,accAbsD=0,accD2=0,accPhCov=0,accPhCor=0,accPhCov2=0,accPhCor2=0,accNbrCor=0,accQn=0,accPS=0,accCovMism=0,accAbsDcov=0,accD2cov=0;
        // Accumulate one population-frequency state over a time weight wt.
        // Proper normalisation includes monomorphic waiting intervals; phase
        // correlation is the Cauchy-Schwarz bounded corr(F, K=sum_j y_j), so
        // its denominator Var(K) includes neighbour-neighbour covariance.
        auto observe=[&](const array<double,16>& ff, double wt){
            if(wt<=0.0) return;
            double xb[4]={0,0,0,0}, q[2]={0,0};
            for(int b=0;b<4;b++) for(int m=0;m<NB;m++) xb[b]+=ff[idx(b,m)];
            for(int j=0;j<nbits;j++) for(int b=0;b<4;b++) for(int m=0;m<NB;m++) if(m&(1<<j)) q[j]+=ff[idx(b,m)];
            double p=xb[2]+xb[3];
            double H=2*p*(1-p);
            double Q=2*(xb[0]*xb[1]+xb[2]*xb[3]);
            double Cs[5]={0,0,0,0,0};
            for(int b=0;b<4;b++) for(int m=0;m<NB;m++) Cs[(b>=2?1:0)+__builtin_popcount((unsigned)m)] += ff[idx(b,m)];
            double absD=0,D2=0;
            for(int s=0;s<ns;s++) for(int t2=0;t2<ns;t2++){
                double pr=Cs[s]*Cs[t2]; absD+=pr*abs(s-t2); D2+=pr*(s-t2)*(s-t2);
            }
            double absDcov=0,D2cov=0;
            for(int cm=0;cm<NB;cm++){
                double ccs[5]={0,0,0,0,0};
                for(int b=0;b<4;b++) for(int mm=0;mm<NB;mm++){
                    int sc=(b>=2?1:0)+__builtin_popcount((unsigned)(mm&cm));
                    ccs[sc]+=ff[idx(b,mm)];
                }
                double aa=0,dd=0;
                for(int s=0;s<ns;s++) for(int t2=0;t2<ns;t2++){
                    double pr=ccs[s]*ccs[t2]; aa+=pr*abs(s-t2); dd+=pr*(s-t2)*(s-t2);
                }
                absDcov+=wmask[cm]*aa; D2cov+=wmask[cm]*dd;
            }
            double Hn=0; for(int j=0;j<nbits;j++) Hn += 2*q[j]*(1-q[j]);
            double mism=H+Hn;
            double covmism=H;
            for(int j=0;j<nbits;j++){
                double covj=0; for(int cm=0;cm<NB;cm++) if(cm&(1<<j)) covj+=wmask[cm];
                covmism += covj*2*q[j]*(1-q[j]);
            }
            double qmean=0; for(int j=0;j<nbits;j++) qmean+=q[j]; if(nbits>0) qmean/=nbits;
            double phcov=0;
            for(int j=0;j<nbits;j++){
                double EFy=0;
                for(int b=0;b<4;b++) for(int m=0;m<NB;m++) if((b>=2)&&(m&(1<<j))) EFy+=ff[idx(b,m)];
                phcov += EFy-p*q[j];
            }
            if(nbits>0) phcov/=nbits;
            // Corr(F, K) with K=sum_j y_j; Cauchy-Schwarz gives |rho|<=1,
            // and Var(K) includes neighbour-neighbour covariance.
            double EK=0,EK2=0,EFK=0;
            for(int b=0;b<4;b++) for(int m=0;m<NB;m++){
                int kk=__builtin_popcount((unsigned)m); double w=ff[idx(b,m)];
                EK += kk*w; EK2 += (double)kk*kk*w; if(b>=2) EFK += kk*w;
            }
            double covFK=EFK-p*EK;
            double varF=p*(1-p);
            double varK=EK2-EK*EK;
            double phcor=0.0;
            if(varF>1e-14 && varK>1e-14){
                phcor = covFK/sqrt(varF*varK);
                if(phcor>1.0) phcor=1.0; if(phcor<-1.0) phcor=-1.0;
            }
            double nbrcor=0.0;
            if(kmax==2){
                double Eyy=0; for(int b=0;b<4;b++) Eyy+=ff[idx(b,3)];
                double varq=q[0]*(1-q[0])*q[1]*(1-q[1]);
                if(varq>1e-14){
                    nbrcor=(Eyy-q[0]*q[1])/sqrt(varq);
                    if(nbrcor>1.0) nbrcor=1.0; if(nbrcor<-1.0) nbrcor=-1.0;
                }
            }
            tacc += wt;
            accT+=wt*(H+Q); accH+=wt*H; accQ+=wt*Q; accMism+=wt*mism;
            accAbsD+=wt*absD; accD2+=wt*D2; accAbsDcov+=wt*absDcov; accD2cov+=wt*D2cov;
            accPhCov+=wt*phcov; accPhCor+=wt*phcor;
            accPhCov2+=wt*phcov*phcov; accPhCor2+=wt*phcor*phcor;
            accNbrCor+=wt*nbrcor; accQn+=wt*qmean; accPS+=wt*p; accCovMism+=wt*covmism;
        };
        while(t<Tgen-1e-9){
            int mono=-1; bool ismono=true;
            for(int h=0;h<K;h++) if(cnt[h]>0){ if(mono==-1) mono=h; else {ismono=false;break;} }
            bool didskip=false;
            if(ismono){
                f.fill(0.0); f[mono]=1.0; map_step(f,out);
                double pm=out[mono];
                double qnon=max(0.0,1.0-pm);
                double logpall=(double)M*log1p(-qnon);
                double pall=exp(min(0.0,logpall));
                double pev=-expm1(min(0.0,logpall));
                if(allow_skip && pev>0.0 && pev<0.01 && mu<1e-3 && qnon>0.0){
                    double U=max(udpos(),1e-300);
                    double fail=floor(log(U)/log(max(pall,1e-300)));
                    if(fail<0) fail=0;
                    double event_time=fail+1.0; double tnext=t+event_time;
                    double tseg=min(tnext,Tgen);
                    double wseg=max(0.0,tseg-max(t,burn));
                    observe(f,wseg);
                    if(tnext>=Tgen-1e-9){ t=Tgen; break; }
                    t=tnext;
                    double logP1=log((double)M)+log(qnon)+(double)(M-1)*log1p(-qnon)-log(pev);
                    double P=min(1.0,exp(logP1)), CDF=P, uK=ud();
                    long long Kmut=1;
                    while(uK>CDF && Kmut<M){
                        ++Kmut; P*=((double)(M-Kmut+1)/(double)Kmut)*(qnon/(1.0-qnon));
                        CDF+=P; if(CDF>1.0) CDF=1.0;
                    }
                    if(Kmut>M) Kmut=M; if(Kmut<1) Kmut=1;
                    cnt.fill(0); cnt[mono]=M-Kmut;
                    int last_non=mono; for(int h=0;h<K;h++) if(h!=mono) last_non=h;
                    for(long long tt=0;tt<Kmut;tt++){
                        double uu=ud()*qnon, cum=0; int mut=last_non;
                        for(int h=0;h<K;h++) if(h!=mono){ cum+=out[h]; if(uu<=cum){mut=h;break;} }
                        cnt[mut]++;
                    }
                    for(int h=0;h<K;h++) f[h]=(double)cnt[h]/M;
                    if(phase_project) project_phase(f,f);
                    didskip=true;
                }
            }
            if(didskip) continue;
            // observe the state resident on [t, min(t+1,Tgen))
            double tseg=min(t+1.0,Tgen);
            double wseg=max(0.0,tseg-max(t,burn));
            observe(f,wseg);
            map_step(f,out); sample_counts(rng,out,cnt);
            for(int h=0;h<K;h++) f[h]=(double)cnt[h]/M;
            if(phase_project) project_phase(f,f);
            t+=1.0;
        }
        double denom=max(tacc,1.0);
        rT[rep]=accT/denom; rH[rep]=accH/denom; rQ[rep]=accQ/denom;
        rMism[rep]=accMism/denom; rAbsD[rep]=accAbsD/denom; rD2[rep]=accD2/denom;
        rPhCov[rep]=accPhCov/denom; rPhCor[rep]=accPhCor/denom;
        rPhCov2[rep]=accPhCov2/denom; rPhCor2[rep]=accPhCor2/denom;
        rNbrCor[rep]=accNbrCor/denom; rQn[rep]=accQn/denom; rPS[rep]=accPS/denom; rCovMism[rep]=accCovMism/denom;
        rAbsDcov[rep]=accAbsDcov/denom; rD2cov[rep]=accD2cov/denom;
        gsl_rng_free(rng);
    }
    auto avg=[&](const vector<double>& v){ double s=0; for(double z:v) s+=z; return s/R; };
    auto se=[&](const vector<double>& v,double m){ double s=0; for(double z:v) s+=(z-m)*(z-m); return sqrt(s/((double)R*(R-1))); };
    double mT=avg(rT),mH=avg(rH),mQ=avg(rQ),mMism=avg(rMism),mAbsD=avg(rAbsD),mD2=avg(rD2),mPhCov=avg(rPhCov),mPhCor=avg(rPhCor),mPhCov2=avg(rPhCov2),mPhCor2=avg(rPhCor2),mNbrCor=avg(rNbrCor),mQn=avg(rQn),mPS=avg(rPS),mCovMism=avg(rCovMism),mAbsDcov=avg(rAbsDcov),mD2cov=avg(rD2cov);
    printf("%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g\n",
        mT,mH,mQ,mMism,mAbsD,mD2,mPhCov,mPhCor,mNbrCor,mQn,mPS,mPhCov2,mPhCor2,mCovMism,
        se(rT,mT),se(rH,mH),se(rQ,mQ),se(rMism,mMism),se(rAbsD,mAbsD),se(rD2,mD2),
        se(rPhCov,mPhCov),se(rPhCor,mPhCor),se(rNbrCor,mNbrCor),se(rQn,mQn),se(rPS,mPS),
        se(rPhCov2,mPhCov2),se(rPhCor2,mPhCor2),se(rCovMism,mCovMism),
        mAbsDcov,mD2cov,se(rAbsDcov,mAbsDcov),se(rD2cov,mD2cov));
    if(print_raw){
        for(int rep=0;rep<R;rep++)
            printf("RAW %d %.12g %.12g %.12g\n",rep,rT[rep],rH[rep],rQ[rep]);
    }
}
