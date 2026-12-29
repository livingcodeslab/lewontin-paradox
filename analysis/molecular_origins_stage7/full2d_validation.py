import numpy as np, math, time
import mpmath as mp
from scipy.special import betaincinv, betainc, gammaincinv, gammainc, gammaln
import importlib.util as _ilu, os as _os
import os
_sp=_ilu.spec_from_file_location('s6fullval', _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))),'molecular_origins_stage6','model.py'))
m=_ilu.module_from_spec(_sp); _sp.loader.exec_module(m)

def solve2d(Nc,g,lam,pN=8,vN=60,dps=40):
    mp.mp.dps=dps
    M=.2*Nc; U=m.U; mu=m.MU; delta=m.DELTA
    # x_p grid: x=1-Gammainc(betap, c(1-p)), betap=4Mmu/3, c=4MU delta
    betap=4*M*mu/3; c_p=4*M*U*delta
    xp_edges=np.linspace(1e-7,1-1e-7,pN+1)
    xp_cent=.5*(xp_edges[:-1]+xp_edges[1:])
    # compute y=gammaincinv(betap, 1-x), p=1-y/c; w=dx/dp=c*f(y)
    def p_coeff(x):
        prob=1.0-x
        if prob<=0: y=0.0
        else: y=float(gammaincinv(betap,prob))
        p=1.0-y/c_p
        if p<0: p=0.0
        # log f_gamma(y)
        if y<=0:
            lf=mp.mpf('-inf')
            f=mp.mpf(0)
        else:
            lf=(betap-1)*math.log(y)-y-gammaln(betap)
            f=mp.e**lf
        w=c_p*f # dx/dp
        fprime=f*((betap-1)/y-1) if y>0 else mp.mpf(0)
        w2=-c_p*c_p*fprime # d2x/dp2
        pm=mp.mpf(p)
        bp=2*mp.mpf(U)*mp.mpf(delta)*pm*(1-pm)+(2*mp.mpf(mu)/3)*(1-2*pm)
        Dgen=pm*(1-pm)/(2*mp.mpf(M))
        Dgenp=(1-2*pm)/(2*mp.mpf(M))
        bx=bp*w+Dgen*w2
        Dx=Dgen*w*w
        Dxp=Dgenp*w+2*Dgen*w2
        ax=bx-Dxp
        return pm,p,ax,Dx
    # evaluate p coeffs at p faces and cell centers maybe
    # v grid: alpha=2Mmu/3; if alpha<=? use Beta CDF coord xv else graded v
    alpha=2*M*mu/3
    use_beta=(alpha<=1.0)
    # for now require use_beta
    assert use_beta
    xv_edges=np.linspace(0,1,vN+1); xv_cent=.5*(xv_edges[:-1]+xv_edges[1:])
    vcent=betaincinv(alpha,alpha,xv_cent)
    logB=2*gammaln(alpha)-gammaln(2*alpha)
    # 2D coeffs: p at centers for v drift; p at faces for pflux; v at faces for vflux; p(x) at centers
    pcent=[]; pvals=[]
    for x in xp_cent:
        pm,pv,_,_=p_coeff(x); pcent.append(pm); pvals.append(pv)
    # p face coefficients ax,Dx for faces between p cells i,i+1: xp_edges[i+1]
    pface={}
    for jf in range(1,pN):
        pm,pv,ax,Dx=p_coeff(xp_edges[jf])
        pface[jf]=(ax,Dx,pv)
    # v face coefficients for each sign and p cell i: need pcent[i], v at xv_edges
    vface_v=[]; wvface=[]
    for jf in range(1,vN):
        xf=xv_edges[jf]; vf=float(betaincinv(alpha,alpha,xf)); vface_v.append(vf)
        lw=(alpha-1)*(math.log(vf)+math.log1p(-vf))-logB
        wvface.append(mp.e**mp.mpf(lw))
    # block Thomas arrays size N=2*pN
    N=b2=2*pN
    A=[mp.zeros(N,N) for _ in range(vN)]; B=[mp.zeros(N,N) for _ in range(vN)]; C=[mp.zeros(N,N) for _ in range(vN)]
    def idx(i,sg): return sg*pN+i
    # p flux within B_j for each v cell
    for j in range(vN):
        dy=mp.mpf(float(xv_edges[j+1]-xv_edges[j]))
        # p faces
        for jf in range(1,pN):
            ax,Dx,pv=pface[jf]
            iL=jf-1; iR=jf; h=mp.mpf(float(xp_cent[iR]-xp_cent[iL]))
            for sg in (0,1):
                # note p flux sign-independent, same coeff sign? ax,Dx from p coordinate; no sign factor
                if Dx<=0:
                    ca,cb=(ax,mp.mpf(0)) if ax>=0 else (mp.mpf(0),ax)
                else:
                    lm=ax*h/Dx
                    if abs(lm)<mp.mpf('1e-14'):
                        ca=Dx/h+ax/2; cb=-Dx/h+ax/2
                    elif lm>0:
                        e=mp.e**(-lm) if lm<200 else mp.mpf(0)
                        den=1-e; ca=ax/den; cb=-ax*e/den
                    else:
                        e=mp.e**(lm) if lm>-200 else mp.mpf(0)
                        den=e-1; ca=ax*e/den; cb=-ax/den
                # flux Jp=ca q_L+cb q_R; cell iL has right flux subtracted: -Jp*dy; cell iR has left flux added: +Jp*dy
                B[j][idx(iL,sg),idx(iL,sg)] += -dy*ca
                B[j][idx(iL,sg),idx(iR,sg)] += -dy*cb
                B[j][idx(iR,sg),idx(iL,sg)] += +dy*ca
                B[j][idx(iR,sg),idx(iR,sg)] += +dy*cb
        # v flux coupling within same p/sign; faces jf between v cells jf-1,jf? We need A/B/C blocks across j; easier assemble v flux terms now into A/B/C? They depend p_i and sign, and coefficients between cell j-1,j.
    # Build v flux contributions: for each face jf=1..vN-1 (between v cell jL=jf-1 and jR=jf), for each p i, sign
    for jf in range(1,vN):
        xf=xv_edges[jf]; vf=vface_v[jf-1]; wv=wvface[jf-1]
        jL=jf-1; jR=jf
        h=mp.mpf(float(xv_cent[jR]-xv_cent[jL]))
        dyL=mp.mpf(float(xv_edges[jf]-xv_edges[jf-1])) # not used in flux formula? distance in x coordinate h
        # cell widths for integral factor dx_i (in x coordinate? xp_cent diff)
        for i in range(pN):
            dx=mp.mpf(float(xp_edges[i+1]-xp_edges[i]))
            # p at center pm
            pm=mp.mpf(pcent[i])
            # Dgen_v=v(1-v)/(2Mp)
            Dgen=mp.mpf(vf)*(1-mp.mpf(vf))/(2*mp.mpf(M)*pm)
            # generator v in x_v: az=wv*2Ug p sgn v(1-v); Dz=Dgen*wv^2
            Dz=Dgen*wv*wv
            for si,sgn in enumerate((1.0,-1.0)):
                az=wv*2*mp.mpf(U)*mp.mpf(g)*pm*sgn*mp.mpf(vf)*(1-mp.mpf(vf))
                if Dz<=0:
                    ca,cb=(az,mp.mpf(0)) if az>=0 else (mp.mpf(0),az)
                else:
                    lm=az*h/Dz
                    if abs(lm)<mp.mpf('1e-14'):
                        ca=Dz/h+az/2; cb=-Dz/h+az/2
                    elif lm>0:
                        e=mp.e**(-lm) if lm<200 else mp.mpf(0)
                        den=1-e; ca=az/den; cb=-az*e/den
                    else:
                        e=mp.e**(lm) if lm>-200 else mp.mpf(0)
                        den=e-1; ca=az*e/den; cb=-az/den
                # flux Jv = ca q_L+cb q_R; multiply dx (p-cell width in xp coordinate)
                # cell jL equation gets -Jv*dx on RHS -> coefficients -dx*ca on q_jL, -dx*cb on q_jR in B[jL]? and q_jR equation +Jv*dx
                # jL block is diagonal in j; jR equation couples to jL via A[jR]
                B[jL][idx(i,si),idx(i,si)] += -dx*ca
                C[jL][idx(i,si),idx(i,si)] += -dx*cb # q_jR coefficient located in C of jL
                A[jR][idx(i,si),idx(i,si)] += +dx*ca
                B[jR][idx(i,si),idx(i,si)] += +dx*cb
    # reaction switching within each cell volume dx*dy
    for j in range(vN):
        dy=mp.mpf(float(xv_edges[j+1]-xv_edges[j]))
        for i in range(pN):
            dx=mp.mpf(float(xp_edges[i+1]-xp_edges[i]))
            vol=dx*dy
            # plus eq: +lam(q_minus -q_plus)*vol
            B[j][idx(i,0),idx(i,0)] += -mp.mpf(lam)*vol
            B[j][idx(i,0),idx(i,1)] += mp.mpf(lam)*vol
            B[j][idx(i,1),idx(i,1)] += -mp.mpf(lam)*vol
            B[j][idx(i,1),idx(i,0)] += mp.mpf(lam)*vol
    # solve block tridiagonal homogeneous via block Thomas forward q_j = U_j q_{j+1}
    Ublk=[None]*vN
    Ublk[0]=-B[0]**(-1)*C[0]
    for j in range(1,vN-1):
        Bt=B[j]+A[j]*Ublk[j-1]
        Ublk[j]=-Bt**(-1)*C[j]
    Kt=B[vN-1]+A[vN-1]*Ublk[vN-2]
    # null vector of Kt; use mpmath eigsy? Kt size N; need null vector. Use SVD unavailable? We can solve Kt x=0 by row reduction with mpmath; N small.
    # use mpmath lu? Implement Gaussian elimination on Kt to get nullspace
    # convert to list, find row with pivot, eliminate
    Mmat=[[Kt[i,j] for j in range(N)] for i in range(N)]
    # Choose last column free variable=1 and solve first N-1 equations? K rank N-1; use LU solve for first N-1 cols? Find nonzero minor via pivot; use mp.lu_solve on N×N with rank deficient set one column removed?
    # Instead find null vector by row reduction RREF
    piv=[]; r=0
    for c in range(N):
        # find pivot
        pr=None
        for i in range(r,N):
            if abs(Mmat[i][c])>mp.mpf('1e-40'):
                # scale threshold relative? 
                if pr is None or abs(Mmat[i][c])>abs(Mmat[pr][c]): pr=i
        if pr is None: continue
        Mmat[r],Mmat[pr]=Mmat[pr],Mmat[r]
        pv=Mmat[r][c]
        Mmat[r]=[x/pv for x in Mmat[r]]
        for i in range(N):
            if i!=r and abs(Mmat[i][c])>mp.mpf('1e-50'):
                fac=Mmat[i][c]; Mmat[i]=[Mmat[i][k]-fac*Mmat[r][k] for k in range(N)]
        piv.append(c); r+=1
        if r==N-1: break
    free=[c for c in range(N) if c not in piv]
    if not free: return None
    cfree=free[0]
    vec=[mp.mpf(0)]*N; vec[cfree]=1
    for i,c in enumerate(piv):
        # equation x_c + sum_free Mmat[i][f] x_f=0; assume only one free? rank N-1
        s=mp.mpf(0)
        for f in free: s+=Mmat[i][f]*vec[f]
        vec[c]=-s
    qs=[None]*vN; qs[vN-1]=vec
    for j in range(vN-2,-1,-1):
        qs[j]=[sum(Ublk[j][row,col]*qs[j+1][col] for col in range(N)) for row in range(N)]
    # normalize sum q * dx*dy
    Z=mp.mpf(0)
    for j in range(vN):
        dy=mp.mpf(float(xv_edges[j+1]-xv_edges[j]))
        for i in range(pN):
            dx=mp.mpf(float(xp_edges[i+1]-xp_edges[i]))
            Z+=(qs[j][idx(i,0)]+qs[j][idx(i,1)])*dx*dy
    # compute moments
    # Gauss-Legendre nodes/weights on [-1,1]
    gx=[-0.8611363115940526,-0.3399810435848563,0.3399810435848563,0.8611363115940526]
    gw=[0.3478548451374538,0.6521451548625461,0.6521451548625461,0.3478548451374538]
    Ew=mp.mpf(0); Ew2=mp.mpf(0); Ev=mp.mpf(0); EQW=mp.mpf(0); EQ=mp.mpf(0)
    for j in range(vN):
        dy=mp.mpf(float(xv_edges[j+1]-xv_edges[j])); vc=mp.mpf(float(vcent[j]))
        for i in range(pN):
            dx0=xp_edges[i+1]-xp_edges[i]; xmid=0.5*(xp_edges[i+1]+xp_edges[i])
            # average q density both signs in cell as uniform approx
            qmass=(qs[j][idx(i,0)]+qs[j][idx(i,1)])/Z
            for xx,wgt in zip(gx,gw):
                px=xmid+0.5*dx0*xx
                _,pv0,_,_=p_coeff(px); pv=mp.mpf(pv0); w0=1-pv
                mass=qmass*mp.mpf(0.5*dx0*wgt)*dy
                Ew+=mass*w0; Ew2+=mass*w0*w0; Ev+=mass*pv*pv*vc*(1-vc)
    H=2*(Ew-Ew2)
    return dict(H=float(H),Ew=float(Ew),Ew2=float(Ew2),EQ=float(2*Ev),T=float(H+2*Ev),pN=pN,vN=vN)

def validate_points():
    import numpy as np, json
    from scipy.optimize import curve_fit
    import model as s7
    out=[]
    lam=.5*s7.lambda_roots(.05)["central"]
    for Nc in [1e8,1e9]:
        vals={}
        for vN in [60,80,100]:
            r=solve2d(Nc,.05,lam,pN=8,vN=vN,dps=36)
            vals[vN]=r["EQ"]
        V=np.array([60,80,100],float);Y=np.array([vals[60],vals[80],vals[100]])
        from scipy.optimize import minimize_scalar
        def sse(q):
            X=np.column_stack([np.ones_like(V), V**(-q)])
            coef=np.linalg.lstsq(X, Y, rcond=None)[0]
            r=X@coef-Y
            return float(np.dot(r, r)), coef
        res=minimize_scalar(lambda q: sse(q)[0], bounds=(0.2,5.0),
                            method="bounded", options={"xatol":1e-12})
        _, coef = sse(float(res.x))
        cond=s7.conditional_slice(Nc,.05,lam)
        row=dict(Nc=float(Nc),lambda_rate=float(lam),pN=8,vN60=float(vals[60]),
                 vN80=float(vals[80]),vN100=float(vals[100]),
                 full_joint_extrap_EQ=float(coef[0]),v_extrap_q=float(res.x),
                 conditional_slice_QS=float(cond["QS"]),
                 conditional_minus_full=float(cond["QS"]-coef[0]))
        out.append(row)
    return out

if __name__ == "__main__":
    import pandas as pd
    rows = validate_points()
    pd.DataFrame(rows).to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),"stage7_full2d_validation.tsv"), sep="\t",
                              index=False, float_format="%.12g")
    print(pd.DataFrame(rows).to_string(index=False))
