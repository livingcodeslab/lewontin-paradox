"""Stationary two- and three-locus checks for livingcodeslab/lewontin-paradox at 6165140.
Run with Python 3.10+, NumPy and SciPy. All parameters below are test fixtures.
The genealogy solver is exact in state space, numerical in arithmetic.
The small-state control instead forms the full four-haplotype chain.
The three-site fixture enumerates the full eight-haplotype chain.
"""
import math
import numpy as np
from scipy.stats import binom
from scipy.linalg import solve


def stationary(P):
    assert np.min(P) >= -1e-14 and np.allclose(P.sum(1), 1, atol=2e-12, rtol=0)
    # Grassmann-Taksar-Heyman elimination, positive sums only.
    # The reversed kernel requires *relative* accuracy in rare states.
    A = P.copy()
    for j in range(len(A)-1,0,-1):
        scale = A[j,:j].sum()
        assert scale > 0, "Underflow or reducible transition matrix"
        A[:j,j] /= scale
        A[:j,:j] += np.outer(A[:j,j],A[j,:j])
    pi=np.ones(len(P))
    for j in range(1,len(P)):
        pi[j]=pi[:j] @ A[:j,j]
    pi/=pi.sum()
    assert min(pi) > 0 and abs(pi.sum() - 1) < 1e-10
    assert np.max(abs(pi @ P - pi)) < 1e-10
    return pi


def pair_system(M, s, k, r, alpha, beta):
    """Return conditional pair survival kernel, sampling weights and marker law.
    The three pair types in each marker-count state are SS, SW, WW.
    Recombination is the independent product mixture from LinkedDynamics.
    A categorical draw at the passenger has one uniformly sampled parent
    within its marker class. Marker mutation follows the mixture.
    """
    assert M >= 2 and 0 <= s <= 1 and 0 <= k <= 1 and 0 <= r <= 1
    assert 0 < alpha < 1 and 0 < beta < 1
    b = s*k
    n = np.arange(M+1)
    q = n/M
    v = q*(1-q)
    qg = q+s*v
    c = q+b*v                         # passenger parent is S
    joint = (1-r)*c + r*c*qg          # S parent AND S gamete marker
    h = beta+(1-alpha-beta)*qg
    joint = (1-alpha)*joint + beta*(c-joint)
    a = np.clip(np.column_stack([joint/h, (c-joint)/(1-h)]),0,1)
    a[0], a[-1] = 0, 1
    P = binom.pmf(n[None,:], M, h[:,None])
    pi = stationary(P)
    rev = P.T*pi[None,:]/pi[:,None]   # parent count i given child count j
    assert np.max(abs(rev.sum(1)-1)) < 1e-7, "Use higher precision for rare states"
    types = [(0,0),(0,1),(1,1)]
    W = np.column_stack([n*(n-1),2*n*(M-n),(M-n)*(M-n-1)])/(M*(M-1))
    valid = W.ravel()>0
    cols = []
    for i in range(M+1):
        # Rows index child types, columns distinct-parent types.
        block = np.zeros((3,3))
        for j,(x,y) in enumerate(types):
            u,w = a[i,x],a[i,y]
            block[j] = (u*w*(1-1/i) if i>=2 else 0,
                        u*(1-w)+(1-u)*w,
                        (1-u)*(1-w)*(1-1/(M-i)) if M-i>=2 else 0)
        cols.append(np.kron(rev[:,i:i+1],block))
    Q = np.hstack(cols)[np.ix_(valid,valid)]
    rho = (pi[:,None]*W).ravel()[valid]
    assert len(rho)==3*M-3 and np.isclose(rho.sum(),1)
    assert Q.min()>=-1e-14 and Q.sum(1).max()<=1+1e-8
    return Q,rho,pi


def reduced(M, s, k, r, alpha, beta, nu):
    Q,rho,pi = pair_system(M,s,k,r,alpha,beta)
    assert 0<=nu<=.5
    eye = np.eye(len(Q))
    one = np.ones(len(Q))
    t = solve(eye-Q,one)
    H = solve(eye-(1-2*nu)**2*Q,2*nu*(1-nu)*one)
    assert np.max(abs(t-Q@t-1))<1e-8 and np.min(t)>=1-1e-9
    assert H.min()>=-1e-12 and H.max()<=0.5+1e-12
    return float(rho@t),float(rho@H),pi


def forward(M, s, k, r, alpha, beta, nu):
    """Direct enumeration of every count vector and every ordered pair.
    The finite-state stationary equation uses strictly positive mutation.
    """
    assert 0 < nu <= .5
    counts = np.array([(i,j,l,M-i-j-l) for i in range(M+1)
                       for j in range(M-i+1) for l in range(M-i-j+1)])
    X = counts/M                        # AS, AW, aS, aW
    coef = np.array([math.factorial(M)/math.prod(math.factorial(int(c)) for c in row)
                     for row in counts])
    mutation = np.kron([[1-nu,nu],[nu,1-nu]],[[1-alpha,alpha],[beta,1-beta]])
    P = []
    b=s*k
    for x in X:
        y=np.zeros(4)
        for i in range(4):
            for j in range(4):
                w=x[i]*x[j]
                if i%2==1 and j%2==0:
                    y[i]+=w*(1-s)
                    y[i-1]+=w*(s-b)
                    y[j]+=w*b
                else:
                    y[i]+=w
        p,q=y[0]+y[1],y[0]+y[2]
        z=((1-r)*y+r*np.outer([p,1-p],[q,1-q]).ravel())@mutation
        P.append(coef*np.prod(z**counts,axis=1))
    weights=stationary(np.array(P))
    p,q=X[:,0]+X[:,1],X[:,0]+X[:,2]
    D=X[:,0]-p*q
    H=weights@(2*p*(1-p))*M/(M-1)
    # Check the stationary flux and the distinct-copy estimator.
    lam=(1-2*nu)**2
    flux=weights@(2*b*(1-2*p)*D-2*b*b*D**2)
    assert abs((1-lam*(1-1/M))*H-(2*nu*(1-nu)+lam*flux))<1e-11
    marker=np.bincount(counts[:,0]+counts[:,2],weights,minlength=M+1)
    return float(H),marker


def test():
    count=0
    for M in (2,3,4,6):
        for s,k,r in [(0,1,0),(.25,0,0),(.25,.5,.125),(.25,1,1),(.8,1,0)]:
            for nu in (.01,.125):
                args=(M,s,k,r,.125,.0625,nu)
                T,H,pi=reduced(*args)
                full,fpi=forward(*args)
                assert abs(H-full)<2e-11 and max(abs(pi-fpi))<2e-11
                if s*k==0:
                    assert abs(T-M)<2e-10
                    assert abs(H-2*M*nu*(1-nu)/(1+4*(M-1)*nu*(1-nu)))<2e-11
                count+=1
    print(f"Passed {count} full-chain comparisons")
    print("M  s   k    r       T       T/M       H_distinct")
    for M in (4,8,16,32,64,128):
        for s,k,r in [(0,1,0),(.25,0,0),(.25,.5,.125),(.25,1,0),(.25,1,1)]:
            T,H,_=reduced(M,s,k,r,.125,.0625,.01)
            print(f"{M:2} {s:.2f} {k:.1f} {r:.3f} {T:9.5f} {T/M:.7f} {H:.9f}")


def compositions(total, categories):
    if categories == 1:
        yield (total,)
        return
    for i in range(total+1):
        for rest in compositions(total-i, categories-1):
            yield (i,)+rest


# Three sites: S=1 at flanks, A=1 at the GC-conserving A/T center.
# Contiguous interval masks in binary LCR. Include no event, both partial
# tracts and a full tract. Per-offspring fixture, not an inferred length law.
INTERVALS = ((0, .25), (6, .125), (3, .125), (7, .5))


def choose(i, j, mask, delta, carry):
    """Distribution conditional on baseline i, alternative j and mask.
    A shared uniform variate selects all covered markers. The center uses
    that same variate at the fair threshold if biased carry is disabled.
    """
    diff = (j & mask & 5).bit_count() - (i & mask & 5).bit_count()
    f = .5 + delta * np.sign(diff)
    c = f if carry else .5
    out = np.zeros(8)
    cuts = sorted([0.,c,f,1.])
    for lo,hi in zip(cuts,cuts[1:]):
        u = (lo+hi)/2
        take = mask & ((5 if u<f else 0) | (2 if u<c else 0))
        out[(i & ~take) | (j & take)] += hi-lo
    return out


def tract(M,delta,carry,alpha=.125,beta=.0625,nu=.01,intervals=INTERVALS):
    """Direct stationary solution for the eight haplotypes. Use M=2,3,4."""
    assert 2<=M<=4 and 0<=delta<=.5 and 0<alpha<1 and 0<beta<1 and 0<nu<=.5
    assert all(mask in (0,1,2,3,4,6,7) and w>=0 for mask,w in intervals)
    assert abs(sum(w for mask,w in intervals)-1)<1e-13
    counts = np.array(list(compositions(M,8)))
    X = counts/M
    coef = np.array([math.factorial(M)/math.prod(math.factorial(int(c)) for c in row)
                     for row in counts])
    C = np.array([[sum(w*choose(i,j,mask,delta,carry) for mask,w in intervals)
                   for j in range(8)] for i in range(8)])
    assert np.allclose(C.sum(2),1)
    marker = np.array([[1-beta,beta],[alpha,1-alpha]])
    center = np.array([[1-nu,nu],[nu,1-nu]])
    mutation = np.kron(np.kron(marker,center),marker)
    Y = np.einsum("ai,aj,ijk->ak",X,X,C) @ mutation
    P = np.exp(np.log(Y) @ counts.T)*coef[None,:]
    pi = stationary(P)
    p = X @ ((np.arange(8)[:,None] & np.array([4,2,1]))>0)
    H = (pi@(2*p*(1-p)))*M/(M-1)
    # Work with the expected pre-mutation shift at each population state.
    center_a = ((np.arange(8) & 2)>0).astype(float)
    shift = np.einsum("ai,aj,ij->a",X,X,C@center_a)-p[:,1]
    lam = (1-2*nu)**2
    linear = pi @ (2*(1-2*p[:,1])*shift)
    quadratic = pi @ (2*shift**2)
    assert abs(pi @ shift)<1e-12  # label exchange symmetry
    assert abs((1-lam*(1-1/M))*H[1]-2*nu*(1-nu)-lam*(linear-quadratic))<1e-11
    if not carry or delta==0:
        assert abs(shift).max()<1e-12
    # Aggregate the stationary law by the four flank haplotype counts.
    groups = counts[:,[0,1,4,5]]+counts[:,[2,3,6,7]]
    _,idx = np.unique(groups,axis=0,return_inverse=True)
    law = np.bincount(idx.ravel(),pi)
    return float(H[1]),float((H[0]+H[2])/2),law,float(linear),float(quadratic)


def check_tract():
    delta = .25
    for i,j,expected in [(0,7,.75),(2,5,.25),(1,6,.5)]:
        for a,b in ((i,j),(j,i)):
            z = choose(a,b,7,delta,True)
            assert z[[2,3,6,7]].sum()==expected
    print("M  three-site arm   H_center    H_flanks_mean  linear        quadratic")
    for M in (2,3,4):
        H0 = 2*M*.01*.99/(1+4*(M-1)*.01*.99)
        for name,d,carry in [("neutral",0,True),("flanks",delta,False),("linked",delta,True)]:
            H,F,law,L,B=tract(M,d,carry)
            if name!="linked":
                assert abs(H-H0)<2e-11
            if name=="flanks":
                flank_law=law
            if name=="linked":
                assert np.max(abs(law-flank_law))<2e-11
            print(f"{M}  {name:14s} {H:.10f}  {F:.10f}    {L:.10f}  {B:.10f}")


if __name__=="__main__":
    test()
    check_tract()
