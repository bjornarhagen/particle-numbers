"""231. Independently check angular moments and finite images."""
from cmath import rect
import csv
from fractions import Fraction as Q
from math import cos, pi, sin, sqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
STATES = {
    "left": (-7,[1],-7), "rest": (0,[1],0), "right": (11,[1],11),
    "swap1": (-1,[2,0,1],-1), "swap2": (-1,[1,0,2],1),
    "A": (-3,[6,0,3,0,2,0,1],-3), "B": (-3,[2,0,1,0,6,0,3],1),
    "C": (-6,[3,0,1+1j,0,0,-6,0,-2-2j],-1),
    "node": (0,[1,-1],""), "mixture": (-1,[1,0,1],""), "mismatch": (0,[1],0),
}


def pairs(name):
    """Return 2N times density, current and derivative density."""
    m,v,w = STATES[name]
    moments = [{},{},{}]
    for a,u in enumerate(v,m):
        for b,z in enumerate(v,m):
            if name=="mixture" and a!=b:
                continue
            # Only small Gaussian integer coefficients appear here.
            x = u*z.conjugate()
            for t,val in enumerate((int(x.real),int(x.imag))):
                for col,k in zip(moments,(2,a+b,2*a*b)):
                    key = a-b,t
                    col[key] = col.get(key,0)+k*val
    return tuple(lambda k,t,c=c:c.get((k,t),0) for c in moments)


def derivatives(name,trap,s):
    i,j,k = pairs(name)
    # 2U absorbs the factor 2 multiplying the force.
    def force(l,t):
        if trap=="offset":
            return 4*s if t==0 and abs(l)==1 else 0
        if trap=="free":
            return 0
        v = {(1,1):-2,(-1,1):2,(3,0):2,(-3,0):2}
        return v.get((l,t),0)+3*i(l,t)//(2 if name=="mixture" else 1)

    # All states have width at most 7. Density squared has width 14.
    slope,accel = {},{}
    for n in range(-16,17):
        for t in (0,1):
            r = 1-t
            slope[n,t] = (-1)**t*n*(2*j(n,r)+s*(i(n-1,r)+i(n+1,r)))
            kin = 4*k(n,t)+4*s*(j(n-1,t)+j(n+1,t))
            kin += i(n-2,t)+2*i(n,t)+i(n+2,t)
            potential = sum(l*(i(n-l,0)*force(l,t)-(-1)**t*i(n-l,1)*force(l,r))
                            for l in range(-7,8))
            accel[n,t] = -n*n*(kin+n*n*i(n,t))-n*potential
    return slope,accel


def responses():
    for name,(_,_,winding) in STATES.items():
        i,j,k = pairs(name)
        n = i(0,0)
        for trap in (["offset"] if name=="mismatch" else ["free","common"]):
            sp,ap = derivatives(name,trap,1)
            sm,am = derivatives(name,trap,-1)
            if name=="mixture":
                for sign,obs in [(1,(sp,ap)),(-1,(sm,am))]:
                    for col,ref in zip(obs,derivatives("rest",trap,sign)):
                        assert all(col[key]==2*ref[key] for key in ref)
            f = {key:Q(sp[key]+sm[key],2*n) for key in sp}
            d = {key:Q(ap[key]-am[key],n) for key in ap}
            for col in (f,d):
                assert all(v==(-1)**t*col[-m,t] for (m,t),v in col.items())
                assert col[0,0]==col[0,1]==0
            # Recover J from D alone by descending through the finite list.
            current = {}
            for m in reversed(range(16)):
                for t in (0,1):
                    v = -d[m+1,t]/(8*(m+1)**2)-current.get((m+2,t),0)
                    assert v==Q(j(m,t),n)+int(name=="mismatch" and m==t==0)
                    assert f[m,1-t]==(-1)**(1-t)*2*m*v
                    current[m,t] = v
            power = [Q(sum(v*v for v in a.values()),n*n) for a in (ap,am)]
            yield (name,trap,f[2,0],f[2,1],d[1,0],d[1,1],Q(j(0,0),n),
                   current[0,0],winding,*power)


def value(label,x):
    z = rect(1,x)
    if label=="C":
        return z**-6*(3+(1+1j)*z**2)*(1-2*z**5)/sqrt(55)
    a = z**-3*(2+z*z)*(3+z**4)/sqrt(50)
    if label=="A":
        return a
    if label=="B":
        return a*(1+3*z**4)/(3+z**4)
    return a*(0.5-z**label)/(1-0.5*z**label)


def lagrange(nodes,target,signals):
    # Interpolate a polynomial equal to one at target and zero elsewhere.
    row = [1]
    for node in nodes:
        if node!=target:
            row = [(a-node*b)/(target-node) for a,b in zip([0]+row,row+[0])]
    return sum(a*b for a,b in zip(row,signals,strict=True))


def images(p,label):
    t = pi/p
    angles = [(4*j+1)*pi/(2*p) for j in range(p)]
    u = [value(label,x) for x in angles]
    nodes = [rect(1,-2*sin(t)*cos(x+t)) for x in angles]
    target = [u[j]*u[(j+1)%p].conjugate()*rect(1,-2*j*t)/p for j in range(p)]
    rows,signals = [],[]
    for l in range(p):
        f = [v*rect(1,l*sin(x)) for x,v in zip(angles,u)]
        # Completing the square gives conj(C_{j-k})/sqrt(p)
        # times one common unit phase that drops out of the density.
        y = [abs(sum(v*rect(1,(j-k)*(j-k-p)*t)
                     for k,v in enumerate(f)))**2/p for j in range(p)]
        rows.append(y)
        signal = sum(v*rect(1,(1-2*j)*t+pi) for j,v in enumerate(y))/p
        assert abs(signal-sum(x*a**l for x,a in zip(target,nodes)))<1e-11
        signals.append(signal)
    if p<=8:
        for a,x in zip(nodes,target):
            assert abs(lagrange(nodes,a,signals)-x)<1e-6
    return rows


def clocks():
    sizes = (2,3,4,5,6,7,8,16)
    for p in sizes:
        # At the origin, the only possible partner is p-1-j.
        for j in range(p):
            for k in range(j):
                assert (1+2*(j+k+1))%(2*p)
                assert ((j+k+1)%p==0)==(k==p-1-j)
        # The phase over a complete residue period, tested incrementally.
        for m in range(2*p):
            for h in (4,8,16,56,112):
                phase = sum(2*(m+r)+1 for r in range(h))%(2*p)
                if h%p==0:
                    assert phase==(h%2)*p
                if m==1:
                    assert (phase==h*h%(2*p))==(h%p==0)
        base = images(p,"A")
        images(p,"C")
        peaks,raw = [],[]
        for h in (4,8,16,56,112):
            y = images(p,"B" if h==4 else h)
            diff = [max(abs(u-v) for u,v in zip(a,b)) for a,b in zip(y,base)]
            peak = max(diff)
            assert (peak<1e-11 if h%p==0 else peak>1e-6)
            peaks.append(peak)
            raw.append(diff[0])
        if p in (8,16):
            assert raw[int(p==16)]<1e-11
        yield (p,p,(p+1)//2,1,1 if p<16 else "",1,
               *(f"{x:.6f}" for x in peaks+raw[:2]))


def verify(name,columns,expected):
    with (HERE/(name+".csv")).open() as src:
        rows = csv.reader(src)
        assert next(rows)==columns.split()
        count = 0
        for actual,want in zip(rows,expected,strict=True):
            assert actual==list(map(str,want)),(name,actual,want)
            count += 1
    return count


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    a = verify("response","state trap F2r F2i D1r D1i true_mu inferred_mu W power_plus power_minus",
               responses())
    b = verify("clocks","P rank rank_zero forward inverse peaks B h8 h16 h56 h112 raw_B raw_h8",
               clocks())
    if "--details" in sys.argv:
        print(f"{a} current comparisons, {b} free clocks, 7 launches per clock")
    print("231 verified")
