"""240. Energy and detector error of two shifted internal references."""
from cmath import exp, phase
import csv
from fractions import Fraction as Q
from itertools import product
from math import acos, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
WAVES = {
    "plane": (8,288,1,9,3,{3:1}),
    "A": (9,616,Q(8,25),Q(173,25),-3,{-3:6,-1:3,1:2,3:1}),
    "B": (7,352,Q(8,25),Q(77,25),1,{-3:2,-1:1,1:6,3:3}),
    "C": (9,456,Q(1,5),Q(16,5),-2,{-2:2,0:1j}),
}


def settings(p):
    return ("120",Q(3,2)),("60",Q(1,2)),("small",Q(1,2*p))


def designs():
    chi = Q(22,7*8)
    assert Q(10,7)*chi/3+chi**2/16<Q(1,5)
    assert Q(23,40)**2<(5-Q(9,4))/8
    assert Q(10,7*8)+Q(4,5)<1
    previous = 1
    for p in (4,7,8,9,13,16,32,64,128,256,1024):
        for label,h in settings(p):
            alpha = acos(1-h)
            slope = 3*p*alpha/pi
            energy = 12*p*alpha**2/(5*pi*pi)
            corners = [Q((2*x-y-z)**2,16*h*h)+Q((z-y)**2,16*h*(2-h))
                       for x,y,z in product((-1,1),repeat=3)]
            assert max(corners)==1/h**2
            if label=="120":
                full = energy
            if label=="60":
                assert abs(4*energy/full-1)<1e-12
            if label=="small":
                assert 12/(5*pi*pi)<energy<previous and energy<4/15
                previous = energy
            applicable = p%4==0
            if applicable:
                k = p//2
                c = (-1)**(p//4)
                assert k*(p-k)%(2*p)==(p if c<0 else 0)
                for factor in (1,Q(99,100)):
                    errors = [-c*(-1)**j*h*factor/p for j in range(p)]
                    estimate = 1+c*sum((-1)**j*v/h for j,v in enumerate(errors))
                    assert estimate==1-factor
            near = int(abs(energy*5*pi*pi/12-1)<.01) if label=="small" else ""
            yield (p,label,h,f"{slope:.6f}",f"{energy:.6f}",3*h/(8*p),h/p,
                   int(applicable),near)


def winding(links,p,l):
    a = list(links)
    for j in range(1,len(a)):
        a[j] += 2*pi*round((a[j-1]-a[j])/(2*pi))
    sums = [sum(a[r::l])/(2*pi) for r in range(l)]
    assert all(abs(x-round(x))<1e-8 for x in sums)
    return [(round(x)+p//2)%p-p//2 for x in sums]


def trial(p,l,rho,v,h):
    n = p*l
    delta = 2*pi/p
    eps = float(3*rho*h/(8*p))
    idx = range(p)
    c = [exp(1j*pi*k*(p-k)/p) for k in idx]
    roots = [exp(1j*k*delta) for k in idx]
    kernel = [sum(c[k]*roots[j*k%p] for k in idx)/p for j in idx]
    scale = sum(abs(m)**2 for m in v.values())
    alpha = acos(1-h)
    # On a selected plateau, each incoming mode picks up the free
    # multiplier plus a change proportional to the reference column.
    transfer = [[{m:c[m%p]*roots[j*m%p]+kernel[j]*(exp(1j*q)-1) for m in v}
                 for j in idx] for q in (0,alpha,-alpha)]

    def sinc(d):
        x = d*pi/n
        return sin(x)/x if d else 1

    factors = {(a,b):sinc(a-b)/scale for a,b in product(v,repeat=2)}
    links = [0]*n
    raw = [0]*n
    worst = angle = 0
    for r in range(l):
        ref = int(4*r<l)
        x = (ref+(r+0.5)/l)*delta
        u = {m:y*exp(1j*m*x) for m,y in v.items()}
        inputs = [sum(u[m]*roots[m*j%p] for m in v) for j in idx]
        signal = []
        for j in idx:
            y = []
            for s in range(3):
                z = {m:u[m]*transfer[s][j][m] for m in v}
                intensity = sum((z[a]*z[b].conjugate()).real*w
                                for (a,b),w in factors.items())
                sign = 1 if ((j+1)*(r+1)+3*s+j*s)%7<3 else -1
                y.append(intensity+sign*eps)
            signal.append(complex((2*y[0]-y[1]-y[2])/(4*float(h)),
                                  (y[2]-y[1])/(4*sin(alpha))))
        relative = [1]
        for k in range(1,p):
            z = c[k].conjugate()*sum(signal[j]*roots[-j*k%p] for j in idx)
            ratio = z*scale/(inputs[0]*inputs[k].conjugate())
            worst = max(worst,abs(ratio-1))
            angle = max(angle,abs(phase(ratio)))
            relative.append(z.conjugate()/abs(z))
        for k in idx:
            a = phase(relative[(k+1)%p]/relative[k])
            links[r+l*((k+ref)%p)] = raw[r+l*k] = a
    return worst,angle,winding(links,p,l),winding(raw,p,l)


def controls():
    for name,(p,l,rho,kappa,w,v) in WAVES.items():
        assert l%4==0 and 256*kappa<=p*l*rho and kappa<rho*((p+1)//2)**2
        for label,h in settings(p):
            worst,angle,correct,raw = trial(p,l,rho,v,h)
            yield (name,label,p,l,3*rho*h/(8*p),f"{worst:.6f}",f"{angle:.6f}",w,
                   sum(t!=w for t in correct),sum(t!=w for t in raw))


def save(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("designs","P angle h slope energy epsilon cancel applicable near",designs())
    save("controls","state angle P L epsilon relative phase W misses raw_misses",controls())
