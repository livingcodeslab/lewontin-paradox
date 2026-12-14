"""Exact finite-draw check for the paper's sign response.
A central W/S locus contributes -1 on the W-bearing path.
One +1 contribution at each of -d and +d, no other variants.
The callable run is arbitrarily long. The model has two geometric components.
Within each component left and right reach are independent, with probability p.
Each draw gives -1, 0 or +1 with probabilities (1-p)^2, 2p(1-p), p^2.
"""
import numpy as np
m=np.array([16.9,724.7])
w=m*np.array([.99475,.00525]);w/=sum(w)
def error_rate(d,n):
    p=(1-1/m)**d
    a=[]
    for x in p:
        pm=np.array([1.])
        for _ in range(n):
            pm=np.convolve(pm,[(1-x)**2,2*x*(1-x),x**2])
        a.append(pm)
    sign=w[0]*np.arange(-n,n+1)[:,None]+w[1]*np.arange(-n,n+1)
    return np.dot(w,2*p-1),np.sum(np.outer(*a)[sign>0])
print('distance, true B, P(estimated B>0) for 16, 64, 256, 1024 draws per component')
for d in [14,15,16,17,18,20,22]:
    print(d,*[round(v,6) for v in [error_rate(d,16)[0],*[error_rate(d,n)[1] for n in [16,64,256,1024]]]])
