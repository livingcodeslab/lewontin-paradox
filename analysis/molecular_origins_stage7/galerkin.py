import numpy as np, math, sys, warnings
from scipy.special import roots_jacobi, eval_jacobi
from scipy.linalg import solve, qr
sys.path.insert(0,'/moosefs/erikg/lewontin-paradox/analysis/molecular_origins_stage7')
import model as m

def p_mats(Nc,K,np_quad=24):
    # quadrature p marginal
    beta=4*.2*Nc*m.MU/3
    if beta<=100: nl,nh=np_quad,np_quad
    else: nl,nh=np_quad,np_quad
    pq=m.p_quadrature(Nc,n_low=nl,n_high=nh)
    p=pq['p']; w=pq['w']
    mean=np.sum(w*p); std=math.sqrt(max(np.sum(w*(p-mean)**2),1e-300))
    z=(p-mean)/std
    # QR weighted vandermonde
    A=np.sqrt(w)[:,None]*np.vander(z,K+1,increasing=True)
    Q,R=np.linalg.qr(A,mode='reduced')
    d=np.sign(np.diag(R)); d[d==0]=1.0
    R=d[:,None]*R
    Q=Q*d[None,:]
    C=np.linalg.inv(R)  # coefficients g = V C, positive diagonal convention
    # derivatives wrt p
    V=np.vander(z,K+1,increasing=True)
    Vp=np.zeros_like(V); Vpp=np.zeros_like(V)
    for j in range(1,K+1): Vp[:,j]=j*z**(j-1)/std
    for j in range(2,K+1): Vpp[:,j]=j*(j-1)*z**(j-2)/std**2
    G=V@C; Gp=Vp@C; Gpp=Vpp@C
    # check orthonormal
    M=G.T@(w[:,None]*G)
    bp=2*m.U*m.DELTA*p*(1-p)+(2*m.MU/3)*(1-2*p)
    Dp=p*(1-p)/(2*.2*Nc)
    P=np.zeros((K+1,K+1))
    for j in range(K+1):
        Lg=bp*Gp[:,j]+Dp*Gpp[:,j]
        P[:,j]=G.T@(w*Lg) # P[k,j]=∫g_k Lg_j? transpose later
    # Actually columns j test? symmetrize
    P=0.5*(P+P.T)
    Cmat=np.einsum('i,ij,ik->jk',w*p,G,G)
    Emat=np.einsum('i,ij,ik->jk',w/p,G,G)
    Amat=Emat/(2*0.2*Nc) # 1/(2M)*E[gg/p]
    return dict(G=G,Gp=Gp,p=p,w=w,P=P,C=Cmat,E=Emat,A=Amat,mean=mean,std=std,
                pp=np.einsum('i,ij->j',w,(p[:,None]**2)*G))

def v_mats(Nv,Nc):
    alpha=2*.2*Nc*m.MU/3; a=alpha-1
    Nq=max(2*Nv+10,50)
    xx,wJ=roots_jacobi(Nq,a,a)
    wv = wJ * (0.5 * 2.0**(-2.0*a))  # dv = dx/2, v^a(1-v)^a = 2^{-2a} w_J
    P=np.empty((Nv+2,Nq)); P[0]=1
    for n in range(1,Nv+2): P[n]=eval_jacobi(n,a,a,xx)
    dP=np.zeros((Nv+1,Nq)); ddP=np.zeros((Nv+1,Nq))
    for n in range(1,Nv+1):
        dP[n]=(n+2*a+1)/2*eval_jacobi(n-1,a+1,a+1,xx)
    for n in range(2,Nv+1):
        ddP[n]=(n+2*a+1)*(n+2*a+2)/4*eval_jacobi(n-2,a+2,a+2,xx)
    norms=np.array([np.sum(wv*P[n]*P[n]) for n in range(Nv+1)])
    sn=np.sqrt(norms)
    Pn=(P[:Nv+1]/sn[:,None]).T  # q,n
    dPn_x=(dP/sn[:,None]).T; ddPn_x=(ddP/sn[:,None]).T
    dPn=2.0*dPn_x  # d/dv
    ddPn=4.0*ddPn_x  # d2/dv2
    v=(xx+1.0)/2.0
    WC=np.zeros((Nv+1,Nv+1)); WE=np.zeros_like(WC); WA=np.zeros_like(WC)
    for mm in range(Nv+1):
        WC[mm,:]=wv@(Pn * (v*(1-v)*dPn[:,mm])[:,None])
        WE[mm,:]=wv@(Pn * ((1-2*v)*dPn[:,mm])[:,None])
        WA[mm,:]=wv@(Pn * (v*(1-v)*ddPn[:,mm])[:,None])
    vcoeff=np.einsum('q,qn,q->n',wv,Pn,2*v*(1-v))
    return dict(Pn=Pn,dPn=dPn,ddPn=ddPn,w=wv,xx=xx,norms=norms,sn=sn,
                WC=WC,WE=WE,WA=WA,vcoeff=vcoeff)

def solve_gal_spec(Nc,g,lam,K=2,Nv=32):
    pm=p_mats(Nc,K)
    vm=v_mats(Nv,Nc)
    M=pm['G'].shape[1]; N=Nv+1
    dim=2*M*N
    # unknown index (s,k,n)
    def idx(s,k,n): return (s*M+k)*N+n
    A=np.zeros((dim,dim)); b=np.zeros(dim)
    C=pm['C'];E=pm['E'];Am=pm['A'];Pp=pm['P']
    WC=vm['WC'];WE=vm['WE'];WA=vm['WA']
    for s in (0,1):
        sgn=1 if s==0 else -1
        for j in range(M):
            for mm in range(N):
                row=idx(s,j,mm)
                # P reaction
                for k in range(M): A[row,idx(s,k,mm)]+=Pp[j,k]
                # drift/diff
                for k in range(M):
                    coeffC=2*m.U*g*sgn*C[j,k]
                    coeffE=m.MU/3*E[j,k]
                    coeffA=Am[j,k]
                    for n in range(N):
                        val=coeffC*WC[mm,n]+coeffE*WE[mm,n]+coeffA*WA[mm,n]
                        if val!=0: A[row,idx(s,k,n)]+=val
                # switching
                A[row,idx(s,j,mm)]-=lam
                A[row,idx(1-s,j,mm)]+=lam
    # normalization replace last row (s=1,j=M-1? pick row s=1,k=M-1,n=N-1) with sum over s of ∫q0 dv
    # ∫ q0(v) dv = ∫ w Σ_n x_{0,n} Pn_n dv = x_{0,0} * sn[0] (since ∫w Pn_n=0 n>0)
    # total over signs
    r=idx(1,0,0); A[r,:]=0; b[r]=1
    A[r,idx(0,0,0)]=vm['sn'][0]; A[r,idx(1,0,0)]=vm['sn'][0]
    sol=solve(A,b,assume_a='gen')
    X=sol.reshape(2,M,N)
    # QS=sum_{s,k,n} x * pp[k] * vcoeff[n]
    QS=float(np.einsum('skn,k,n->',X,pm['pp'],vm['vcoeff']))
    # check mass / sign symmetry
    return QS, X.min(), X.max()

