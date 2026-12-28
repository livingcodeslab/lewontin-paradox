#include <bits/stdc++.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
using namespace std;
// Rescaled discrete Wright-Fisher Monte Carlo for the 8-haplotype linked model
// (mode=8) or matched 4-base unlinked/neutral model (mode=4).
// Rates mu,s,r are per-generation rescaled rates preserving M*mu, M*s, M*r.
int main(int argc,char**argv){
    int mode=atoi(argv[1]);
    long long M=atoll(argv[2]); double mu=atof(argv[3]),s=atof(argv[4]),r=atof(argv[5]);
    int R=atoi(argv[6]); double Tgen=atof(argv[7]); unsigned long long seed=strtoull(argv[8],nullptr,10);
    double burnfrac=argc>9?atof(argv[9]):0.1;
    bool allow_skip=(argc>10?atoi(argv[10]):1)!=0;
    double a=2*mu/3;
    mt19937_64* g_rng=nullptr;
    int K=(mode==8?8:4);
    double scores8[8]={0,1,0,1,1,2,1,2};
    double scores4[4]={0,0,1,1};
    auto mapfreq=[&](const array<double,8>& f, array<double,8>& out){
        out.fill(0.0);
        if(mode==8){
            double pf=f[4]+f[5]+f[6]+f[7], py=f[1]+f[3]+f[5]+f[7], mean=pf+py;
            double fs[8],sum=0;
            for(int h=0;h<8;h++){ fs[h]=f[h]*(1.0+s*(scores8[h]-mean)); if(fs[h]<0) fs[h]=0; sum+=fs[h]; }
            double g[8];
            for(int b=0;b<4;b++) for(int y=0;y<2;y++){
                double val=(1-mu)*fs[2*b+y]/sum;
                for(int bb=0;bb<4;bb++) if(bb!=b) val+=(mu/3)*fs[2*bb+y]/sum;
                g[2*b+y]=val;
            }
            double hh[8];
            for(int b=0;b<4;b++){ hh[2*b]=(1-a)*g[2*b]+a*g[2*b+1]; hh[2*b+1]=a*g[2*b]+(1-a)*g[2*b+1]; }
            if(r>0){
                double xb[4]={hh[0]+hh[1],hh[2]+hh[3],hh[4]+hh[5],hh[6]+hh[7]};
                double yv[2]={hh[0]+hh[2]+hh[4]+hh[6],hh[1]+hh[3]+hh[5]+hh[7]};
                for(int b=0;b<4;b++) for(int y=0;y<2;y++){ double eq=xb[b]*yv[y]; hh[2*b+y]=(1-r)*hh[2*b+y]+r*eq; }
            }
            double tot=0; for(int h=0;h<8;h++){ if(hh[h]<0) hh[h]=0; tot+=hh[h]; }
            for(int h=0;h<8;h++) out[h]=hh[h]/tot;
        } else {
            double p=f[2]+f[3], mean=p;
            double fs[4],sum=0;
            for(int b=0;b<4;b++){ fs[b]=f[b]*(1.0+s*(scores4[b]-mean)); if(fs[b]<0) fs[b]=0; sum+=fs[b]; }
            for(int b=0;b<4;b++){
                double val=(1-mu)*fs[b]/sum;
                for(int bb=0;bb<4;bb++) if(bb!=b) val+=(mu/3)*fs[bb]/sum;
                out[b]=val;
            }
            double tot=0; for(int b=0;b<4;b++){ if(out[b]<0) out[b]=0; tot+=out[b]; }
            for(int b=0;b<4;b++) out[b]/=tot;
        }
    };
    auto splitmix64=[](uint64_t x){
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    };
    auto sample_counts=[&](gsl_rng* rng, const array<double,8>& p, array<long long,8>& cnt){
        long long rem=M; double used=0; cnt.fill(0);
        for(int k=0;k<K-1;k++){
            double pk=p[k]/max(1e-300,1.0-used); pk=min(1.0,max(0.0,pk));
            long long d=(long long)gsl_ran_binomial(rng,pk,(unsigned int)rem);
            if(d<0) d=0; if(d>rem) d=rem;
            cnt[k]=d; rem-=d; used+=p[k];
        }
        cnt[K-1]=rem;
    };
    // deterministic equilibrium guess: for mode8 product; mode4 focal class equilibrium
    double disc=(s-2*a)*(s-2*a)+4*s*a; double ps=(s>0?((s-2*a)+sqrt(disc))/(2*s):0.5);
    double peq[8]={0};
    if(mode==8){ double x[4]={(1-ps)/2,(1-ps)/2,ps/2,ps/2}; for(int b=0;b<4;b++) for(int y=0;y<2;y++) peq[2*b+y]=x[b]*(y?ps:1-ps); }
    else { peq[0]=(1-ps)/2; peq[1]=(1-ps)/2; peq[2]=ps/2; peq[3]=ps/2; }
    vector<double> repT(R),repH(R),repQ(R);
    #pragma omp parallel for schedule(dynamic)
    for(int rep=0;rep<R;rep++){
        gsl_rng* rng=gsl_rng_alloc(gsl_rng_mt19937);
        gsl_rng_set(rng, (unsigned long)splitmix64(seed ^ (0x9e3779b97f4a7c15ULL * (unsigned long long)(rep + 1))));
        array<long long,8> cnt{}; array<double,8> f{}, out{};
        auto ud=[&](){ return gsl_rng_uniform(rng); };
        auto udpos=[&](){ return gsl_rng_uniform_pos(rng); };
        long long rem=M; double used=0;
        for(int k=0;k<K-1;k++){ double pk=peq[k]/max(1e-300,1-used); pk=min(1.0,max(0.0,pk)); long long d=(long long)gsl_ran_binomial(rng,pk,(unsigned int)rem); if(d<0)d=0; if(d>rem)d=rem; cnt[k]=d; rem-=d; used+=peq[k]; }
        cnt[K-1]=rem;
        for(int k=0;k<K;k++) f[k]=(double)cnt[k]/M;
        double t=0, burn=burnfrac*Tgen, accT=0, accH=0, accQ=0, tacc=0;
        while(t < Tgen-1e-9){
            int mono=-1; bool ismono=true;
            for(int k=0;k<K;k++) if(cnt[k]>0){ if(mono==-1) mono=k; else {ismono=false;break;} }
            bool didskip=false;
            if(ismono){
                f.fill(0); f[mono]=1.0; mapfreq(f,out);
                double pm=out[mono];
                double qnon=max(0.0,1.0-pm);
                // exact probability of at least one non-monomorphic draw
                double logpall=(double)M*log1p(-qnon);
                double pall=exp(min(0.0,logpall));
                double pev=-expm1(min(0.0,logpall));
                if(allow_skip && pev>0.0 && pev<0.01 && mu<1e-3 && qnon>0.0){
                    double U=max(udpos(),1e-300);
                    double fail=floor(log(U)/log(max(pall,1e-300)));
                    if(fail<0) fail=0;
                    double event_time=fail+1.0;
                    double tnext=t+event_time;
                    if(tnext>burn) tacc += (tnext-max(t,burn));
                    t=tnext;
                    // Conditioned on >=1 mutation event, draw total K>=1 from
                    // Binomial(M,qnon) conditioned K>=1 (exact conditional law;
                    // includes multi-mutant events rather than forcing K=1).
                    double logP1=log((double)M)+log(qnon)+(double)(M-1)*log1p(-qnon)-log(pev);
                    double P=min(1.0,exp(logP1));
                    double CDF=P;
                    double uK=ud();
                    long long Kmut=1;
                    while(uK>CDF && Kmut<M){
                        ++Kmut;
                        P *= ((double)(M-Kmut+1)/(double)Kmut)*(qnon/(1.0-qnon));
                        CDF += P;
                        if(CDF>1.0) CDF=1.0;
                    }
                    if(Kmut>M) Kmut=M;
                    if(Kmut<1) Kmut=1;
                    cnt.fill(0); cnt[mono]=M-Kmut;
                    int last_non=mono;
                    for(int k=0;k<K;k++) if(k!=mono) last_non=k;
                    for(long long tt=0; tt<Kmut; ++tt){
                        double u=ud()*qnon, cum=0.0; int mut=last_non;
                        for(int k=0;k<K;k++) if(k!=mono){ cum+=out[k]; if(u<=cum){mut=k;break;} }
                        cnt[mut]+=1;
                    }
                    for(int k=0;k<K;k++) f[k]=(double)cnt[k]/M;
                    didskip=true;
                }
            }
            if(!didskip){
                mapfreq(f,out); sample_counts(rng,out,cnt);
                for(int k=0;k<K;k++) f[k]=(double)cnt[k]/M;
                t+=1.0; if(t>burn) tacc+=1.0;
            }
            if(t>burn){
                double H,Q;
                if(mode==8){ double xb[4]={f[0]+f[1],f[2]+f[3],f[4]+f[5],f[6]+f[7]}; double pf=xb[2]+xb[3]; H=2*pf*(1-pf); Q=2*(xb[0]*xb[1]+xb[2]*xb[3]); }
                else { double pf=f[2]+f[3]; H=2*pf*(1-pf); Q=2*(f[0]*f[1]+f[2]*f[3]); }
                accT+=H+Q; accH+=H; accQ+=Q;
            }
        }
        double denom=max(tacc,1.0);
        repT[rep]=accT/denom; repH[rep]=accH/denom; repQ[rep]=accQ/denom;
        gsl_rng_free(rng);
    }
    double mT=0,mH=0,mQ=0;
    for(int i=0;i<R;i++){ mT+=repT[i]; mH+=repH[i]; mQ+=repQ[i]; }
    mT/=R; mH/=R; mQ/=R;
    auto se=[&](const vector<double>& v,double m){ double s=0; for(double z:v) s+=(z-m)*(z-m); return sqrt(s/((double)R*(R-1))); };
    printf("%.12g %.12g %.12g %.6g %.6g %.6g\n",mT,mH,mQ,se(repT,mT),se(repH,mH),se(repQ,mQ));
}
