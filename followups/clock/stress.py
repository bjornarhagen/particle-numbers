"""Diagnostics for the moving-site proof, evaluated from sparse coefficients.
All evaluation of trigonometric functions here is diagnostic, not a certificate.
"""
from fractions import Fraction as Q
from itertools import product
from math import pi,tau,isqrt,atan2,sqrt
from cmath import exp
import json

def cis(x):
    return exp(1j*tau*float(x%1))

def angle(z):
    return Q(atan2(z.imag,z.real)/tau)

def build(roots,b):
    v=[1,b]
    for root in roots:
        v=[j-root*k for j,k in zip([0]+v,v+[0])]
    return v

def pell(h):
    u,v=1,0
    for _ in range(h):
        u,v=3*u+4*v,2*u+3*v
    assert u*u==1+2*v*v and not v%2
    return v

def trial(q,k=0,d=3):
    # t/pi is 1/q or sqrt(2). Reduce quadratics before trigonometry.
    n=d.bit_length()
    assert d==2**n-1
    if q:
        alpha=Q(1,q)
        ms=[1+2*q*20000*256**j for j in range(n)]
        rho=cis(-alpha/2)
        name='pi/'+str(q)
    else:
        alpha=Q(isqrt(2*(1<<400)),1<<200)
        ms=[1+k*pell(11+5*j) for j in range(n)]
        rho=1+0j if k==2 else cis(-3*alpha/8)
        name='pi*sqrt(2) k='+str(k)
    a=cis(alpha)
    eta=cis(d*alpha)
    assert abs(eta-1)>.1
    sites0=[Q(j,d) for j in range(d)]
    r=[cis(x-d*alpha/2) for x in sites0]
    b=.017*cis(Q(7,103))
    def test_roots(b):
        return [(-b*cis(alpha/2)*u*(eta-1)/d).real for u in r]
    if sum(v<0 for v in test_roots(b))!=d//2:b=-b
    assert sum(v<0 for v in test_roots(b))==d//2
    def A(x,b):
        z=b*cis(x)
        h=lambda z:(1+z/a)/(1+z)
        return (eta.conjugate()-1)/(1j*d)*(rho*h(z)-rho.conjugate()*h(z.conjugate()))
    target=[A(x,b) for x in sites0]
    assert min(map(abs,target))>1e-7
    if not q and k==2:
        assert all(A(x,0)==0 for x in sites0)
    # Choose the nearest phase center at each step in turns.
    groups=[j for j in range(n) for _ in range(2**j)]
    goals=[[angle(t.conjugate())+(Q(1,4) if j!=g else Q(0)) for j in range(n)]
           for g,t in zip(groups,target)]
    sites=sites0[:]
    for j,m in enumerate(ms):
        assert m>2*(d+1+sum(ms[:j]))
        for l,x in enumerate(sites):
            y=goals[l][j]
            sites[l]=(round(m*x-y)+y)/m
            assert abs(sites[l]-x)<=Q(1,2*m)
    roots=[cis(x) for x in sites]
    F=build(roots,b)
    E=[c*cis(alpha*j*j/2) for j,c in enumerate(F)]
    # The launch count is checked numerically by a separate angular polygon.
    steps=1<<16
    Z=[cis(Q(i,steps)) for i in range(steps)]
    def horner(z):
        y=0j
        for c in E[::-1]:y=y*z+c
        return y
    U=[horner(z) for z in Z]
    gap=min(map(abs,U))-tau/steps*sum(j*abs(c) for j,c in enumerate(E))
    turn=sum(float(angle(y/x)) for x,y in zip(U,U[1:]+U[:1]))
    assert gap>1e-7 and abs(turn-d//2)<1e-8
    phase=slow=direct=0.
    dominant=1.
    max_drift=0.
    matrix=[]
    for l,x in enumerate(sites):
        p=sum(1j*j*c*cis(j*x) for j,c in enumerate(F))
        assert abs(p)>.1
        row=[]
        for j,m in enumerate(ms):
            rho_m=cis(-alpha*m*m/2)
            def shifted(y):
                return sum(c*cis(j*y) for j,c in enumerate(F))
            D=rho_m*shifted(x-m*alpha)/p+(rho_m*shifted(x+m*alpha)/p).conjugate()
            slow=max(slow,abs(D-target[l])/abs(target[l]))
            phase=max(phase,abs(cis(m*x)-cis(goals[l][j])))
            formula=(D*cis(m*x)).real/2
            # Independent evaluation of both shifted spectra after applying U_t.
            G=sum(c*cis(u*x-u*u*alpha/2)/2 for j0,c in enumerate(E)
                  for u in (j0+m,j0-m))
            response=(1j*G/p).imag
            direct=max(direct,abs(response-formula))
            row.append(response)
        matrix.append(row)
        max_drift=max(max_drift,float(abs(sites0[l]-x)))
        for signs in product((-1,1),repeat=n):
            signed=signs[groups[l]]*sum(t*s for t,s in zip(row,signs))
            dominant=min(dominant,2*signed/abs(target[l]))
    assert phase<1/(8*n) and slow<1/(8*n)
    assert direct<1e-12 and dominant>.75
    return dict(wait=name,d=d,frequencies=ms,launch_turns=round(turn),launch_gap_diagnostic=gap,
                origin_shift_max_turns=max_drift,max_fast_chord=phase,
                max_relative_slow_error=slow,limit_min_modulus=min(map(abs,target)),
                limit_phase=[rho.real,rho.imag],min_signed_margin_ratio=dominant,
                max_response_discrepancy=direct,matrix=matrix,
                signed_checks=d*2**n,sites=[[str(x.numerator),str(x.denominator)] for x in sites])

def finite_cover():
    # Exhaust representative arithmetic for modest q,N without relying on a prime factorization.
    worst=0
    count=0
    skipped=0
    for q in range(2,200):
        for N in range(1,26):
            for d in (2*N+1,2*N+3):
                n=d.bit_length()
                H=(2*n+1)*d+2
                selected=[]
                for j in range(n):
                    V=H*3**j
                    good={m%d for m in range(V-d,V+d) if m*m%q and d*m%q}
                    if len(good)!=d:break
                    selected.append(V)
                if len(selected)==n:
                    width=(d+1)//2+n*d
                    assert H>2*width
                    full=width+sum(selected)
                    assert 2*full+1==H*3**n
                    worst=max(worst,full)
                    count+=1
                    skipped+=(d>2*N+1)
                    break
            else:raise AssertionError((q,N))
    return dict(cases=count,denominator_range=[2,199],N_range=[1,25],
                first_d_failed=skipped,largest_upper_band=worst)

def run():
    return dict(moving=[trial(2),trial(3,d=7),trial(4),trial(0,1),trial(0,2)],
                arithmetic=finite_cover())

if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
