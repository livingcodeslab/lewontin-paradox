#include <bits/stdc++.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
using namespace std;
// Stage 5 rescaled discrete WF: focal four-nucleotide site only (4 states)
// with antisymmetric ordered donor/recipient copying bias b_ar:
// q(a,r)=1/2+b_ar, b_ra=-b_ar, |b_ar|<=1/2.
// B[0,1]=alpha (A over T), B[2,3]=gamma (G over C),
// B[S,W]=delta (calibrated S-over-W), B[W,S]=-delta.
// Expected event map M_i = f_i*(1 + 2*(B f)_i), one-generation copy map
// g=(1-u)f+uM, then JC mutation (mu/3 to each other base) and WF sampling.
static inline uint64_t splitmix64(uint64_t x){
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
int main(int argc,char**argv){
    long long M=atoll(argv[1]);
    double mu=atof(argv[2]), u=atof(argv[3]), delta=atof(argv[4]);
    double alpha=atof(argv[5]), gamma=atof(argv[6]);
    int R=atoi(argv[7]); double Tgen=atof(argv[8]); unsigned long long seed=strtoull(argv[9],nullptr,10);
    double burnfrac=argc>10?atof(argv[10]):0.2;
    int print_raw=argc>11?atoi(argv[11]):0;
    double B[4][4]={{0,alpha,-delta,-delta},
                    {-alpha,0,-delta,-delta},
                    {delta,delta,0,gamma},
                    {delta,delta,-gamma,0}};
    auto sample_counts=[&](gsl_rng* rng, const double p[4], long long cnt[4]){
        long long rem=M; double used=0.0; cnt[0]=cnt[1]=cnt[2]=cnt[3]=0;
        for(int k=0;k<3;k++){
            double pk=p[k]/max(1e-300,1.0-used); pk=min(1.0,max(0.0,pk));
            long long d=(long long)gsl_ran_binomial(rng,pk,(unsigned int)rem);
            if(d<0)d=0; if(d>rem)d=rem;
            cnt[k]=d; rem-=d; used+=p[k];
        }
        cnt[3]=rem;
    };
    auto map_step=[&](const double f[4], double out[4]){
        double ev[4];
        for(int i=0;i<4;i++){
            double bi=0; for(int j=0;j<4;j++) bi += B[i][j]*f[j];
            ev[i]=f[i]*(1.0+2.0*bi);
            if(ev[i]<-1e-14){ fprintf(stderr,"negative event map %g\n",ev[i]); exit(2); }
            if(ev[i]<0.0) ev[i]=0.0;
        }
        double zev=0; for(int i=0;i<4;i++) zev+=ev[i];
        for(int i=0;i<4;i++) ev[i]/=zev;
        double g[4];
        for(int i=0;i<4;i++) g[i]=(1.0-u)*f[i]+u*ev[i];
        double z=0;
        for(int i=0;i<4;i++){ out[i]=(1.0-4.0*mu/3.0)*g[i]+mu/3.0; z+=out[i]; }
        for(int i=0;i<4;i++) out[i]/=max(z,1e-300);
    };
    vector<double> rT(R),rH(R),rQ(R),rQW(R),rQS(R),rP(R);
    #pragma omp parallel for schedule(dynamic)
    for(int rep=0;rep<R;rep++){
        gsl_rng* rng=gsl_rng_alloc(gsl_rng_mt19937);
        gsl_rng_set(rng,(unsigned long)splitmix64(seed ^ (0x9e3779b97f4a7c15ULL*(unsigned long long)(rep+1))));
        long long cnt[4]={M/4,M/4,M/4,M/4};
        cnt[0] += M - cnt[0]-cnt[1]-cnt[2]-cnt[3];
        double f[4]={(double)cnt[0]/M,(double)cnt[1]/M,(double)cnt[2]/M,(double)cnt[3]/M};
        double t=0.0, tacc=0.0, burn=burnfrac*Tgen;
        double accH=0,accQ=0,accQW=0,accQS=0,accP=0;
        auto observe=[&](const double ff[4], double wt){
            if(wt<=0.0) return;
            double p=ff[2]+ff[3];
            double H=2*p*(1-p);
            double QW=2*ff[0]*ff[1], QS=2*ff[2]*ff[3];
            tacc+=wt; accH+=wt*H; accQ+=wt*(QW+QS); accQW+=wt*QW; accQS+=wt*QS; accP+=wt*p;
        };
        auto ud=[&](){ return gsl_rng_uniform(rng); };
        auto udpos=[&](){ return gsl_rng_uniform_pos(rng); };
        while(t<Tgen-1e-9){
            int mono=-1; bool ismono=true;
            for(int h=0;h<4;h++) if(cnt[h]>0){ if(mono==-1) mono=h; else {ismono=false; break;} }
            bool didskip=false;
            if(ismono){
                double fm[4]={0,0,0,0}, outm[4]; fm[mono]=1.0;
                map_step(fm,outm);
                double pm=outm[mono];
                double qnon=max(0.0,1.0-pm);
                double logpall=(double)M*log1p(-qnon);
                double pall=exp(min(0.0,logpall));
                double pev=-expm1(min(0.0,logpall));
                if(pev>0.0 && pev<0.01 && mu<1e-3 && qnon>0.0){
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
                    cnt[0]=cnt[1]=cnt[2]=cnt[3]=0; cnt[mono]=M-Kmut;
                    for(long long tt=0;tt<Kmut;tt++){
                        double uu=ud()*qnon, cum=0; int mut=3;
                        for(int h=0;h<4;h++) if(h!=mono){
                            cum+=outm[h];
                            if(uu<=cum){ mut=h; break; }
                        }
                        cnt[mut]++;
                    }
                    for(int h=0;h<4;h++) f[h]=(double)cnt[h]/M;
                    didskip=true;
                }
            }
            if(didskip) continue;
            double tseg=min(t+1.0,Tgen);
            double wseg=max(0.0,tseg-max(t,burn));
            observe(f,wseg);
            double out[4]; map_step(f,out); sample_counts(rng,out,cnt);
            for(int i=0;i<4;i++) f[i]=(double)cnt[i]/M;
            t+=1.0;
        }
        double denom=max(tacc,1.0);
        rT[rep]=accH/denom+accQ/denom; rH[rep]=accH/denom; rQ[rep]=accQ/denom;
        rQW[rep]=accQW/denom; rQS[rep]=accQS/denom; rP[rep]=accP/denom;
        gsl_rng_free(rng);
    }
    auto avg=[&](const vector<double>& v){ double s=0; for(double z:v)s+=z; return s/R; };
    auto se=[&](const vector<double>& v,double m){ double s=0; for(double z:v)s+=(z-m)*(z-m); return sqrt(s/((double)R*(R-1))); };
    double mT=avg(rT),mH=avg(rH),mQ=avg(rQ),mQW=avg(rQW),mQS=avg(rQS),mP=avg(rP);
    printf("%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g\n",
        mT,mH,mQ,mQW,mQS,mP,
        se(rT,mT),se(rH,mH),se(rQ,mQ),se(rQW,mQW),se(rQS,mQS),se(rP,mP),
        (double)R);
    if(print_raw){
        for(int rep=0;rep<R;rep++)
            printf("RAW %d %.12g %.12g %.12g %.12g %.12g %.12g\n",rep,rT[rep],rH[rep],rQ[rep],rQW[rep],rQS[rep],rP[rep]);
    }
}
