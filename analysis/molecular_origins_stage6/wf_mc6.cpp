#include <bits/stdc++.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
using namespace std;
// Stage 6 rescaled discrete WF focal four-state model with autonomous sign switching.
// Normal mode args:
//   wf_mc6 M mu u delta g lam R Tgen seed burn print_raw mode
//   mode: static | switch | redraw
// Transient mode (single sign flip from -g stationary to +g):
//   wf_mc6 transient M mu u delta g R Tburn Ttrans seed
static inline uint64_t splitmix64(uint64_t x){
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
struct Obs { double T,H,Q,QW,QS,P; };
static inline Obs observe(const double f[4]){
    double p=f[2]+f[3]; double H=2*p*(1-p);
    double QW=2*f[0]*f[1], QS=2*f[2]*f[3];
    return Obs{H+QW+QS,H,QW+QS,QW,QS,p};
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);
    if(argc>1 && string(argv[1])=="transient"){
        // transient M mu u delta g R Tburn Ttrans seed
        long long M=atoll(argv[2]);
        double mu=atof(argv[3]), u=atof(argv[4]), delta=atof(argv[5]), g=atof(argv[6]);
        int R=atoi(argv[7]); double Tburn=atof(argv[8]), Ttrans=atof(argv[9]);
        unsigned long long seed=strtoull(argv[10],nullptr,10);
        int NB=100;
        vector<double> rInt(R), rLate(R), rQend(R);
        vector<vector<double>> bins(R, vector<double>(NB,0.0));
        #pragma omp parallel for schedule(dynamic)
        for(int rep=0;rep<R;rep++){
            gsl_rng* rng=gsl_rng_alloc(gsl_rng_mt19937);
            gsl_rng_set(rng,(unsigned long)splitmix64(seed ^ (0x9e3779b97f4a7c15ULL*(unsigned long long)(rep+1))));
            long long cnt[4]={M/4,M/4,M/4,M/4}; cnt[0]+=M-cnt[0]-cnt[1]-cnt[2]-cnt[3];
            double f[4]={(double)cnt[0]/M,(double)cnt[1]/M,(double)cnt[2]/M,(double)cnt[3]/M};
            auto sample_counts=[&](const double p[4], long long out[4]){
                long long rem=M; double used=0.0; out[0]=out[1]=out[2]=out[3]=0;
                for(int k=0;k<3;k++){
                    double pk=p[k]/max(1e-300,1.0-used); pk=min(1.0,max(0.0,pk));
                    long long d=(long long)gsl_ran_binomial(rng,pk,(unsigned int)rem);
                    if(d<0)d=0; if(d>rem)d=rem;
                    out[k]=d; rem-=d; used+=p[k];
                }
                out[3]=rem;
            };
            auto map_step=[&](const double in[4], double sgn, double out[4]){
                double B[4][4]={{0,0,-delta,-delta},{0,0,-delta,-delta},
                                {delta,delta,0,g*sgn},{delta,delta,-g*sgn,0}};
                double ev[4];
                for(int i=0;i<4;i++){
                    double bi=0; for(int j=0;j<4;j++) bi+=B[i][j]*in[j];
                    ev[i]=in[i]*(1.0+2.0*bi);
                    if(ev[i]<-1e-14){ fprintf(stderr,"negative event map %g\n",ev[i]); exit(2); }
                    if(ev[i]<0.0) ev[i]=0.0;
                }
                double zev=0; for(int i=0;i<4;i++) zev+=ev[i];
                for(int i=0;i<4;i++) ev[i]/=zev;
                double gg[4];
                for(int i=0;i<4;i++) gg[i]=(1.0-u)*in[i]+u*ev[i];
                double z=0;
                for(int i=0;i<4;i++){ out[i]=(1.0-4.0*mu/3.0)*gg[i]+mu/3.0; z+=out[i]; }
                for(int i=0;i<4;i++) out[i]/=max(z,1e-300);
            };
            auto ud=[&](){ return gsl_rng_uniform(rng); };
            auto udpos=[&](){ return gsl_rng_uniform_pos(rng); };
            // monomorphic shortcut compatible with fixed sign dynamics: pure-state copy map
            // is independent of sign; mutation mutant allocation is symmetric.
            auto mono_step=[&](long long mono, double sgn, double &ta, double tend) -> bool {
                double fm[4]={0,0,0,0}, outm[4]; fm[mono]=1.0;
                map_step(fm,sgn,outm);
                double pm=outm[mono], qnon=max(0.0,1.0-pm);
                double logpall=(double)M*log1p(-qnon);
                double pall=exp(min(0.0,logpall));
                double pev=-expm1(min(0.0,logpall));
                if(!(pev>0.0 && pev<0.01 && mu<1e-3 && qnon>0.0)) return false;
                double U0=max(udpos(),1e-300);
                double fail=floor(log(U0)/log(max(pall,1e-300)));
                if(fail<0) fail=0;
                double event_time=fail+1.0; double tnext=ta+event_time;
                if(tnext>tend-1e-9){ ta=tend; return true; }
                ta=tnext;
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
                return true;
            };
            auto run_segment=[&](double tstart,double tend,double sgn,bool integrate,
                                 double &intQ,double &intLate,int binOffsetBins){
                double t=tstart; int NBHB=NB;
                while(t<tend-1e-9){
                    int mono=-1; bool ismono=true;
                    for(int h=0;h<4;h++) if(cnt[h]>0){ if(mono==-1) mono=h; else {ismono=false; break;} }
                    if(ismono){
                        double t0=t;
                        if(mono_step(mono,sgn,t,tend)){
                            // Q=0 throughout monomorphic segment
                            continue;
                        }
                        // else fall through deterministic step
                    }
                    double tseg=min(t+1.0,tend);
                    if(integrate){
                        Obs o=observe(f); double w=max(0.0,tseg-t);
                        intQ+=w*o.Q;
                        if(t>=tstart+0.75*(tend-tstart)) intLate+=w*o.Q;
                        int b=(int)floor(NB*(t-tstart)/max(1e-300,tend-tstart));
                        if(b<0)b=0; if(b>=NB)b=NB-1; bins[rep][b]+=w*o.Q;
                    }
                    double out[4]; map_step(f,sgn,out); long long nc[4]; sample_counts(out,nc);
                    for(int i=0;i<4;i++){ cnt[i]=nc[i]; f[i]=(double)cnt[i]/M; }
                    t=tseg;
                }
            };
            double dum1=0,dum2=0;
            // burn under -g
            run_segment(0.0,Tburn,-1.0,false,dum1,dum2,0);
            // measure transient under +g
            double intQ=0,intLate=0;
            run_segment(0.0,Ttrans,+1.0,true,intQ,intLate,0);
            rInt[rep]=intQ; rLate[rep]=intLate; Obs oe=observe(f); rQend[rep]=oe.Q;
            gsl_rng_free(rng);
        }
        auto avg=[&](const vector<double>& v){ double s=0; for(double x:v)s+=x; return s/(double)R; };
        auto se=[&](const vector<double>& v,double m){ double s=0; for(double x:v)s+=(x-m)*(x-m); return sqrt(s/((double)R*(R-1))); };
        double mI=avg(rInt), mL=avg(rLate), mQ=avg(rQend);
        printf("%.12g %.12g %.12g %.12g %.12g %.12g %.12g\n",mI,se(rInt,mI),mL,mQ,se(rQend,mQ),(double)R,Ttrans);
        for(int rep=0;rep<R;rep++)
            printf("RAW %d %.12g %.12g %.12g\n",rep,rInt[rep],rLate[rep],rQend[rep]);
        for(int b=0;b<NB;b++){
            double s=0; for(int rep=0;rep<R;rep++) s+=bins[rep][b];
            double dt=Ttrans/NB;
            printf("BIN %d %.12g %.12g\n",b,(double)b*dt,s/(double)R/dt);
        }
        return 0;
    }
    if(argc<13){
        fprintf(stderr,"usage: wf_mc6 M mu u delta g lam R Tgen seed burn print_raw mode\n"); return 1;
    }
    long long M=atoll(argv[1]);
    double mu=atof(argv[2]), u=atof(argv[3]), delta=atof(argv[4]), g=atof(argv[5]), lam=atof(argv[6]);
    int R=atoi(argv[7]); double Tgen=atof(argv[8]); unsigned long long seed=strtoull(argv[9],nullptr,10);
    double burnfrac=atof(argv[10]); int print_raw=atoi(argv[11]); string mode=argv[12];
    double pf=0.5*(1.0-exp(-2.0*max(0.0,lam)));
    vector<double> rT(R),rH(R),rQ(R),rQW(R),rQS(R),rP(R);
    #pragma omp parallel for schedule(dynamic)
    for(int rep=0;rep<R;rep++){
        gsl_rng* rng=gsl_rng_alloc(gsl_rng_mt19937);
        gsl_rng_set(rng,(unsigned long)splitmix64(seed ^ (0x9e3779b97f4a7c15ULL*(unsigned long long)(rep+1))));
        long long cnt[4]={M/4,M/4,M/4,M/4}; cnt[0]+=M-cnt[0]-cnt[1]-cnt[2]-cnt[3];
        double f[4]={(double)cnt[0]/M,(double)cnt[1]/M,(double)cnt[2]/M,(double)cnt[3]/M};
        auto sample_counts=[&](const double p[4], long long out[4]){
            long long rem=M; double used=0.0; out[0]=out[1]=out[2]=out[3]=0;
            for(int k=0;k<3;k++){
                double pk=p[k]/max(1e-300,1.0-used); pk=min(1.0,max(0.0,pk));
                long long d=(long long)gsl_ran_binomial(rng,pk,(unsigned int)rem);
                if(d<0)d=0; if(d>rem)d=rem;
                out[k]=d; rem-=d; used+=p[k];
            }
            out[3]=rem;
        };
        auto map_step=[&](const double in[4], double sgn, double out[4]){
            double B[4][4]={{0,0,-delta,-delta},{0,0,-delta,-delta},
                            {delta,delta,0,g*sgn},{delta,delta,-g*sgn,0}};
            double ev[4];
            for(int i=0;i<4;i++){
                double bi=0; for(int j=0;j<4;j++) bi+=B[i][j]*in[j];
                ev[i]=in[i]*(1.0+2.0*bi);
                if(ev[i]<-1e-14){ fprintf(stderr,"negative event map %g\n",ev[i]); exit(2); }
                if(ev[i]<0.0) ev[i]=0.0;
            }
            double zev=0; for(int i=0;i<4;i++) zev+=ev[i];
            for(int i=0;i<4;i++) ev[i]/=zev;
            double gg[4];
            for(int i=0;i<4;i++) gg[i]=(1.0-u)*in[i]+u*ev[i];
            double z=0;
            for(int i=0;i<4;i++){ out[i]=(1.0-4.0*mu/3.0)*gg[i]+mu/3.0; z+=out[i]; }
            for(int i=0;i<4;i++) out[i]/=max(z,1e-300);
        };
        auto ud=[&](){ return gsl_rng_uniform(rng); };
        auto udpos=[&](){ return gsl_rng_uniform_pos(rng); };
        int sign = 1;
        double t=0.0, tacc=0.0, burn=burnfrac*Tgen;
        double accH=0,accQ=0,accQW=0,accQS=0,accP=0;
        auto observe_acc=[&](double wt){
            if(wt<=0.0) return;
            Obs o=observe(f);
            tacc+=wt; accH+=wt*o.H; accQ+=wt*o.Q; accQW+=wt*o.QW; accQS+=wt*o.QS; accP+=wt*o.P;
        };
        auto flip_for_dt=[&](double dt){ // approximate accumulated flip probability over dt discrete gens
            if(pf>=0.5){ if(ud()<0.5) sign=-sign; return; }
            if(dt<=0) return;
            double pswitch=0.5*(1.0-pow(max(0.0,1.0-2.0*pf),dt));
            if(ud()<pswitch) sign=-sign;
        };
        while(t<Tgen-1e-9){
            int mono=-1; bool ismono=true;
            for(int h=0;h<4;h++) if(cnt[h]>0){ if(mono==-1) mono=h; else {ismono=false; break;} }
            bool didskip=false;
            if(ismono){
                double fm[4]={0,0,0,0}, outm[4]; fm[mono]=1.0;
                map_step(fm,(mode=="static"?1.0:(mode=="redraw"?1.0:(double)sign)),outm);
                double pm=outm[mono], qnon=max(0.0,1.0-pm);
                double logpall=(double)M*log1p(-qnon);
                double pall=exp(min(0.0,logpall));
                double pev=-expm1(min(0.0,logpall));
                if(pev>0.0 && pev<0.01 && mu<1e-3 && qnon>0.0){
                    double U0=max(udpos(),1e-300);
                    double fail=floor(log(U0)/log(max(pall,1e-300)));
                    if(fail<0) fail=0;
                    double event_time=fail+1.0; double tnext=t+event_time;
                    double tseg=min(tnext,Tgen);
                    double wseg=max(0.0,tseg-max(t,burn));
                    observe_acc(wseg);
                    if(mode=="switch") flip_for_dt(event_time);
                    else if(mode=="redraw") sign=(ud()<0.5?1:-1);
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
            observe_acc(wseg);
            double sgn = (mode=="static"?1.0:(mode=="redraw"?((ud()<0.5)?1.0:-1.0):(double)sign));
            double out[4]; map_step(f,sgn,out); long long nc[4]; sample_counts(out,nc);
            for(int i=0;i<4;i++){ cnt[i]=nc[i]; f[i]=(double)cnt[i]/M; }
            if(mode=="switch") flip_for_dt(1.0);
            else if(mode=="redraw") sign=(ud()<0.5?1:-1);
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
        mT,mH,mQ,mQW,mQS,mP,se(rT,mT),se(rH,mH),se(rQ,mQ),se(rQW,mQW),se(rQS,mQS),se(rP,mP),(double)R);
    if(print_raw){
        for(int rep=0;rep<R;rep++)
            printf("RAW %d %.12g %.12g %.12g %.12g %.12g %.12g\n",rep,rT[rep],rH[rep],rQ[rep],rQW[rep],rQS[rep],rP[rep]);
    }
    return 0;
}
