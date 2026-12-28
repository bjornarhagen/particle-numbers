"""End-to-end diagnostics for the fixed-site construction.
Exact arithmetic for clock reduction before forming doubles. FFTs are diagnostic.
"""
from fractions import Fraction as Q
from math import isqrt,prod,tau
from cmath import exp
from itertools import product
import numpy as np
import json

def phase(turns):
    return exp(1j*tau*float(turns%1))

def multiply(f,g):
    v={}
    for k,u in f.items():
        for j,b in g.items():
            v[k+j]=v.get(k+j,0j)+u*b
    return v

def powers(f):
    return {k:abs(c)**2 for k,c in f.items()}

def spectrum(f,M):
    v=np.zeros(M,complex)
    for k,c in f.items():v[k]=c
    return v

def lag(f,M):
    # No lag wraps onto another when M>4K.
    return np.fft.fft(abs(np.fft.ifft(spectrum(f,M))*M)**2)/M

def count(f,M,half):
    v=spectrum(f,M)
    if half:
        modes=np.fft.fftfreq(M)*M
        v*=np.exp(1j*(tau/(2*M))*modes)
    x=np.fft.ifft(v)
    turn=np.angle(np.roll(x,-1)/x).sum()/tau
    assert abs(turn-round(turn))<1e-7
    return int(round(turn))

def trial(name,a,d):
    w=(d-1)//2
    n=d.bit_length()
    H=(2*n+1)*d+2
    X=[Q(l,d) for l in range(d)]
    sizes=[2**j for j in range(n-1)]+[d+1-2**(n-1)]
    eps=2.0**-16
    beta=phase(d*a/2)
    if sum(phase(x).real>0 for x in X)!=w:beta=-beta
    f={d-w:phase(d*d*a/2),-w:-1,1-w:beta*eps**2,-1-w:eps**4}
    def response(m):
        return 2*phase(-m*m*a/2).imag/d*(phase(-d*m*a)-1)
    def evolve(coeffs,reading):
        # Direct signed-mode multiplier followed by a grid origin shift.
        # Origins place a sample at each unperturbed zero. Phase uses turns.
        origin=-w*a if reading else -d*a/2
        return {k:v*phase(k*origin-(k*k*a/2 if reading else 0)) for k,v in coeffs.items()}
    start=0
    factors=[]
    min_D=1e10
    max_difference=0.
    for j,L in enumerate(sizes):
        h={}
        window=H*3**j-d
        for r in range(d):
            m=window+(r-window)%d
            m=max([m,m+d],key=lambda i:abs(response(i)))
            D=response(m)
            assert abs(D)>1e-7
            min_D=min(min_D,abs(D))
            c=sum(phase(-r*x) for x in X[start:start+L])/d/D
            h[m]=c
            h[-m]=c.conjugate()
        # Verify response without the derived response formula.
        E={d:phase(d*d*a/2),0:-1}
        v=multiply(E,h)
        for l,x in enumerate(X):
            direct=sum(b*phase(k*x-k*k*a/2) for k,b in v.items()).imag/d
            max_difference=max(max_difference,abs(direct-int(start<=l<start+L)))
        start+=L
        factors.append(h)
    assert max_difference<1e-10
    K=w+1+sum(max(h) for h in factors)
    # Tiny coefficients from approximately zero DFT entries can inflate this cap.
    M=d
    while M<=4*K:M*=2
    failures=[0]*8
    results=[]
    max_lag_error=0.
    for signs in product((1,-1),repeat=n):
        P=f
        for s,h in zip(signs,factors):
            ripple={k:1j*eps*s*b for k,b in h.items()}
            ripple[0]=1
            P=multiply(P,ripple)
        if not results:
            reference=powers(P)
            ref_lag=lag(P,M)
        assert powers(P)==reference
        max_lag_error=max(max_lag_error,float(max(abs(lag(P,M)-ref_lag))))
        target=sum(l for s,l in zip(signs,sizes) if s<0)-w
        results.append(target)
        for reading in range(2):
            v=evolve(P,reading)
            for fine in range(2):
                for half in range(2):
                    bad=count(v,M*(4**fine),half)!=(target if reading else 0)
                    failures[4*reading+2*fine+half]+=int(bad)
    assert max_lag_error<1e-10
    return dict(wait=name,d=d,sizes=sizes,predicted=results,eps=eps,K_cap_used=K,grid=M,
                max_lag_error=max_lag_error,max_site_error=max_difference,min_D=min_D,
                sample_disagreements=dict(launch=failures[:4],read=failures[4:]),
                order=['aligned','offset_by_half_step','aligned_4x','offset_by_half_step_4x'])

if __name__=='__main__':
    irr=Q(isqrt(2*(1<<400)),1<<200)
    print(json.dumps([trial(*x) for x in [('pi/2',Q(1,2),3),('pi/3',Q(1,3),5),
          ('pi/4',Q(1,4),7),('pi*sqrt(2)',irr,9)]],sort_keys=True,indent=2))
