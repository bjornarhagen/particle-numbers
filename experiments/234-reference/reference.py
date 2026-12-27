"""234. Three phase settings and one internal reference on a free ring."""
from cmath import exp, phase
import csv
from fractions import Fraction as Q
from itertools import product
from math import ceil, cos, isqrt, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
STATES = {
    "plane": (1,1,9,3), "ripple": (1,1,12,-2),
    "A": (Q(8,25),Q(72,25),Q(173,25),-3),
    "B": (Q(8,25),Q(72,25),Q(77,25),1),
}


def margins():
    for label,(rho,b,k,w) in STATES.items():
        ratio = Q(k,rho)
        p = 2*isqrt(int(ratio))+1
        assert (p//2)**2<=ratio<((p+1)//2)**2
        for camera,cost in (("point",32),("bin",256)):
            level = cost*ratio
            l = max(2,ceil(level/p))
            n = l*p
            assert n-p<level<=n
            eps = 3*Q(rho,8*p if camera=="point" else 32*p)
            taper = Q(1,2) if camera=="point" else Q(rho,16*b)
            slope = Q(n,2*taper)
            energy = Q(4*n,15*taper)
            assert rho*energy>k
            yield label,camera,rho,b,k,p,l,n,eps,taper,slope,rho*energy,b*energy


def checks():
    # Squared error from three signed readings before division by 3.
    assert max(a*a+b*b+c*c-a*b-b*c-c*a
               for a,b,c in product((-1,1),repeat=3))==4
    # 6s(1-s) squared and integrated.
    assert 36*(Q(1,3)-Q(1,2)+Q(1,5))==Q(6,5)
    # cos(pi/4) < 3/4 gives sin(pi/8)>1/4. cos(pi/8)<17/18
    # gives sin(pi/16)>1/6. Also cos(pi/8)>3/4.
    assert Q(1,2)<Q(3,4)**2
    assert Q(3,4)**2<Q(1,2)+Q(1,4)<Q(1,2)+Q(3,8)<Q(17,18)**2
    for m in range(65):
        s = m/64
        q = 2*pi/3*s*s*(3-2*s)
        a,b = 2*(1-cos(q))/3,2*sin(q)/sqrt(3)
        assert abs(abs(1-(a+b)/2)+abs((a-b)/2)-(1-a))<1e-12
        for z in (1,1j):
            v = sum(2*(exp(1j*k*q)*z).real*exp(-2j*k*pi/3) for k in (0,1,-1))/3
            assert abs(v-a*z.real-1j*b*z.imag)<1e-12


def wave(label,x):
    if label=="plane":
        return exp(3j*x)
    if label=="ripple":
        return exp(1j*(4*sin(x)-2*x))
    a,b = (3,1) if label=="A" else (1,3)
    z = exp(1j*x)
    return z**-3*(2+z*z)*(a+b*z**4)/sqrt(50)


def points(camera,r,l,taper):
    if camera=="point":
        return [(r+0.5,1)]
    if r==0 or r==l-1:
        x = taper/2 if r==0 else l-taper/2
        return [(x,taper),(r+0.5,1-taper)]
    return [(r+0.25,0.5),(r+0.75,0.5)]


def trial(label,camera,p,l,error,taper):
    delta = 2*pi/p
    n = p*l
    alpha = 2*pi/3
    idx = range(p)
    c = [exp(1j*pi*k*(p-k)/p) for k in idx]
    readout = [[exp(-1j*j*k*delta)*c[k].conjugate() for j in idx] for k in idx]
    links = [0]*n
    worst = 0
    for r in range(l):
        y = [[0.0]*p for arm in range(3)]
        for h,weight in points(camera,r,l,taper):
            u = [wave(label,delta*(h/l+k)) for k in idx]
            s = min(1,h/taper,(l-h)/taper)
            beta = alpha*s*s*(3-2*s)
            for arm,q in enumerate((0,beta,-beta)):
                f = [u[0]*exp(1j*q),*u[1:]]
                for j in idx:
                    z = sum(c[j-k].conjugate()*f[k] for k in idx)
                    y[arm][j] += weight*abs(z)**2/p
        signal = []
        for j in idx:
            for arm in range(3):
                plus = ((j+1)*(r+1)+3*arm+j*arm)%7<3
                y[arm][j] += error if plus else -error
            signal.append(sum(y[s][j]*exp(-1j*s*alpha) for s in range(3))/3)
        v = [1]
        x = delta*(r+0.5)/l
        for k in range(1,p):
            z = sum(readout[k][j]*signal[j] for j in idx)
            v.append(z.conjugate()/abs(z))
            worst = max(worst,abs(phase(v[k]*wave(label,x)/wave(label,x+k*delta))))
        for k in idx:
            links[r+k*l] = phase(v[(k+1)%p]/v[k])
    raw = round(sum(links[::l])/(2*pi))
    for j in range(1,n):
        links[j] += 2*pi*round((links[j-1]-links[j])/(2*pi))
    totals = [sum(links[r::l])/(2*pi) for r in range(l)]
    turns = [(round(t)+p//2)%p-p//2 for t in totals]
    ok = all(abs(t-round(t))<1e-8 for t in totals)
    ok &= set(turns)=={STATES[label][3]}
    ok &= worst<(pi/8 if camera=="point" else 3*pi/16)
    return f"{worst:.6f}",raw,turns[0],int(ok)


def controls():
    checks()
    for label,camera,_,_,k,p,l,n,eps,taper,*_ in margins():
        result = trial(label,camera,p,l,float(eps),float(taper))
        yield (label,camera,p,n,k,STATES[label][3],"",*result)
    for p in range(2,17):
        a,b = -(p//2),(p+1)//2
        assert b-a==p and max(a*a,b*b)==b*b
        assert all(((m+p)**2-m*m-p*p)%(2*p)==0 for m in range(2*p))
        yield "clock","",p,"",b*b,a,b,"","","",1
    n = 32
    # Phases in turns, at samples counted from the second.
    def profile(sign):
        return [Q(sign,2)+s*s*(3-2*s)/2 for s in (Q(j,n-1) for j in range(n))]
    x,y = profile(1),profile(-1)
    assert x[-1]==1 and y[-1]==0 and all(a-b==1 for a,b in zip(x,y))
    k = Q(6,5)*Q(1,4)*(n+Q(n,n-1))
    assert k<16 and n<32*k
    yield "sparse","point",8,n,k,1,0,"","","",1


def save(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as file:
        writer = csv.writer(file,lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("margins","state camera rho B kappa P L N epsilon taper slope lower upper",margins())
    save("controls","state camera P N kappa W other max_angle raw recovered pass",controls())
