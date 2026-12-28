"""Exact winding via a real projective chart and signed polynomial remainders.
No imported wave code or previously reported arrays. Run with Python 3.12 -B.
"""
from math import gcd,comb
from itertools import product
import json

# Complex pairs stand for a+i sqrt(k)b. Keep a positive common scale per wave.
def plus(z,u):
    return z[0]+u[0],z[1]+u[1]


def times(z,u,k):
    return z[0]*u[0]-k*z[1]*u[1],z[0]*u[1]+z[1]*u[0]


def mul(P,Q,k=1):
    S={}
    for a,c in P.items():
        for b,e in Q.items():
            S[a+b]=plus(S.get(a+b,(0,0)),times(c,e,k))
    return S


def observe(P,K,k):
    assert min(P)==-K and max(P)==K and P[-K]!=(0,0) and P[K]!=(0,0)
    v=[P.get(j,(0,0)) for j in range(-K,K+1)]
    power=[x*x+k*y*y for x,y in v]
    lags=[]
    for d in range(-2*K,2*K+1):
        s=(0,0)
        for j in range(len(v)):
            if 0<=j+d<len(v):
                a,b=v[j]
                s=plus(s,times(v[j+d],(a,-b),k))
        lags.append(s)
    assert lags[2*K]==(sum(power),0)
    return power,lags


def trim(P):
    while P and P[-1]==0:P.pop()
    return P


def primitive(P):
    trim(P)
    if not P:return []
    g=gcd(*P)
    return [x//g for x in P]


def negative_remainder(A,B):
    # Long division up to positive constants, including when the divisor leads negative.
    C=A[:]
    s=1 if B[-1]>0 else -1
    while len(C)>=len(B):
        if C[-1]%B[-1]==0:
            scale=1
            top=C[-1]//B[-1]
        else:
            scale=abs(B[-1])
            top=C[-1]*s
        offset=len(C)-len(B)
        C=[x*scale for x in C]
        for j,b in enumerate(B):C[j+offset]-=top*b
        assert C[-1]==0
        trim(C)
    return primitive([-x for x in C])


def sturm(A,B):
    seq=[primitive(A[:])]
    assert seq[0]
    R=primitive(B[:])
    while R:
        seq.append(R)
        R=negative_remainder(seq[-2],seq[-1])
    def variations(side):
        signs=[(1 if s[-1]>0 else -1)*side**(len(s)-1) for s in seq]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    return variations(-1)-variations(1),seq[-1]


def chart(P,k):
    # z=(1+i sqrt(k) u)/(1-i sqrt(k) u); multiply by (1+k u^2)^K.
    K=max(map(abs,P))
    A,B=[0]*(2*K+1),[0]*(2*K+1)
    for j,coef in P.items():
        hi=K+j
        lo=K-j
        for n in range(2*K+1):
            t=sum(comb(hi,q)*comb(lo,n-q)*(-1)**(n-q)
                  for q in range(max(0,n-lo),min(n,hi)+1))
            t*=(-k)**(n//2)
            a,b=times(coef,(0,t) if n%2 else (t,0),k)
            A[n]+=a
            B[n]+=b
    return A,B


def winding(P,k):
    A,B=chart(P,k)
    if not (A[-1] or B[-1]):return None
    if not B[-1]:
        # Rotate coordinates so the real axis avoids the point at infinity.
        A,B=[-k*x for x in B],A
    ix,H=sturm(B,A)
    if len(H)>1:
        derivative=[n*H[n] for n in range(1,len(H))]
        real,_=sturm(H,derivative)
        assert real>=0
        if real:return None
    assert ix%2==0
    return ix//2


def evolve(P,k,tick):
    # In the Gaussian cases shift the integration origin by tick*pi/4.
    # This makes the phase i^(-tick*j*(j-1)/2), removing all square roots.
    if k==1:
        phase=((1,0),(0,1),(-1,0),(0,-1))
        return {j:times(v,phase[(-tick*(j*(j-1)//2))%4],1) for j,v in P.items()}
    assert k==3
    phase=((2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1))
    return {j:times(v,phase[(-tick*j*j)%6],3) for j,v in P.items()}


def source(K,s,h,eps_den=None):
    if K==2:
        return {0:(2,0),1:(2*s,0),-1:(-2*s,0),2:(s,0),-2:(-s,0)}
    if K==3:
        return mul({0:(5,4*s),1:(4,0),-1:(4,0)},
                   {0:(25,0),1:(-20+8*h,0),-1:(-20-8*h,0),2:(16,0),-2:(16,0)})
    if K==5:
        return mul({0:(10,0),1:(0,15*s),-1:(0,15*s),2:(-24*s,32*s),-2:(24*s,32*s)},
                   {0:(5,0),3:(-9*h,12*h),-3:(9*h,12*h)})
    if K==58:
        # Rebuild from the three linear factors, then invert the clock and center.
        b=mul(mul({1:(1,0),0:(-1,0)},{1:(38,0),0:(37,5)},3),{1:(1,0),0:(4,0)},3)
        base={j-1:(u*65536,v*65536) for j,(u,v) in evolve(b,3,-1).items()}
        base[-2]=(2*38*4,0)
        # Pair the coefficients in the two real ripples with their imaginary multipliers.
        for freq,start,sign in [(7,(-1,1),s),(49,(3,1),h)]:
            u,v=start
            base=mul(base,{0:(4*eps_den,0),freq:(sign*u,sign*v),-freq:(-sign*u,sign*v)},3)
        return base
    if K in (38,50):
        # New Fourier construction at pi/2, d=3. eps=1/L, delta=eps^2.
        L=16384
        base={2:(0,L**4),-1:(-L**4,0),0:(0,-L*L),-2:(1,0)}
        choices={38:[(s,{9:1,7:1,5:1}),(h,{27:2,25:-1,23:-1})],
                 50:[(s,{9:1,11:1,13:1}),(h,{33:2,31:-1,35:-1})]}
        for sign,terms in choices[K]:
            ripple={0:(4*L,0)}
            for j,c in terms.items():
                ripple[j]=ripple[-j]=(0,sign*c)
            base=mul(base,ripple)
        return base
    raise ValueError(K)


def test_geometry():
    for m in range(-6,7):
        for a in ((3,5),(-7,1)):
            assert winding({m:a},1)==m
            assert winding({m:a},3)==m
    # Tangency, repeated common roots, upper and lower orientation, and the chart seam.
    for k in (1,3):
        assert winding({0:(-1,0),1:(1,0)},k) is None
        assert winding({0:(1,0),1:(1,0)},k) is None
        assert winding({0:(1,0),1:(-2,0),2:(1,0)},k) is None
        assert winding({0:(2,0),1:(-2,0),2:(1,0)},k)==0
        assert winding({0:(1,0),1:(-2,0),2:(2,0)},k)==2
        for n in (-1,1):
            assert winding({0:(3,0),n:(2,0)},k)==0
            assert winding({0:(2,0),n:(3,0)},k)==n


def run():
    test_geometry()
    out=[]
    for K,L in [(2,None),(3,None),(5,None),(58,256),(58,64),(50,16384)]:
        k=3 if K==58 else 1
        cases=list(product((1,-1),(1,-1) if K!=2 else (0,)))
        P=[source(K,s,h,L) for s,h in cases]
        data=observe(P[0],K,k)
        assert all(observe(f,K,k)==data for f in P)
        bad=P[0].copy()
        bad[-K]=tuple(-x for x in bad[-K])
        masked=observe(bad,K,k)
        assert masked[0]==data[0] and masked[1]!=data[1]
        times=[0,1] if K==58 else ([0,2] if K==50 else [0,1,2,4])
        answers={j:[winding(evolve(f,k,j),k) for f in P] for j in times}
        assert all(v==0 for v in answers[0])
        if K==3:
            assert data[0]==[4096,5120,13120,11225,13120,5120,4096]
            assert data[1][6:]==[(u,0) for u in [55897,-28160,28864,-17280,11264,0,4096]]
        if K==5:
            assert data[0]==[360000,50625,22500,90625,365625,2500,365625,90625,22500,50625,360000]
        if K==50:assert answers[2]==[-1,1,0,2]
        out.append(dict(K=K,epsilon_denominator=L,tick_denominator=3 if k==3 else 4,
                        signs=cases,turns=answers,verified_powers=len(data[0]),verified_lags=len(data[1]),
                        endpoint_flip_rejected=True))
    # Negative control. Pure-sign factors alone do not prevent interference.
    a=observe(source(38,1,1),38,1)
    b=observe(source(38,-1,1),38,1)
    assert a[1]==b[1] and a[0][10]!=b[0][10]
    return dict(rows=out,failed_shortcut=dict(K=38,mode=-28,same_lags=True,
                 powers_numerator=[a[0][10],b[0][10]],scale=(16384**4*(4*16384)**2)**2))


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
