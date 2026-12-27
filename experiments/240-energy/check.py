"""240. Independent check using bin means of the products before propagation."""
from cmath import rect
import csv
from fractions import Fraction as Q
from math import asin, atan2, pi, sin, sqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
CASES = {
    "plane": (8,288,Q(1),3,[1],3),
    "A": (9,616,Q(8,25),-3,[6,0,3,0,2,0,1],-3),
    "B": (7,352,Q(8,25),-3,[2,0,1,0,6,0,3],1),
    "C": (9,456,Q(1,5),-2,[2,0,1j],-2),
}


def designs():
    # Relative bin bound <1/5 and sin(pi/5)>23/40 by squaring.
    x = Q(11,28)
    assert (Q(1,5)-x*x/16)**2>2*x*x/9
    assert (5-8*Q(23,40)**2)**2>5
    assert Q(1,5)**2>Q(2,64)
    last = 1
    for p in [4,7,8,9,13,16,32,64,128,256,1024]:
        for name,h in zip(("120","60","small"),[Q(3,2),Q(1,2),Q(1,2*p)]):
            turns = asin(sqrt(h/2))/pi
            width = Q(1,4*p)
            slope = turns*1.5/width
            mean = 2*Q(6,5)*turns**2/width
            if name=="small":
                assert 1<p*(2*turns*pi)**2<(pi/3)**2 and mean<last
                last = mean
                near = int(p*(2*turns*pi)**2<1.01)
                if p>=16 or p==7:
                    assert near==(p>=16)
            else:
                near = ""
                assert abs(mean-Q(4*p if name=="60" else 16*p,15))<1e-10
            # Every corner yields zero, a purely real extreme,
            # or the mixed extreme with modulus 1/(2h cos(alpha/2)).
            corners = [0,0]+[1/h**2]*2+[1/(4*h*h*(1-h/2))]*4
            assert max(corners)==1/h**2
            applies = p%4==0
            if applies:
                k = p//2
                for fraction in [Q(1),Q(99,100)]:
                    eps = h*fraction/p
                    z = 1
                    for j in range(p):
                        residue = (-k*(p-k+2*j))%(2*p)
                        assert residue in (0,p)
                        coef = (1 if residue==0 else -1)
                        error = eps if (j+p//4)%2 else -eps
                        z += coef*(2*error+error+error)/(4*h)
                    assert z==1-fraction
            yield (p,name,h,f"{slope:.6f}",f"{mean:.6f}",h*Q(3,8*p),h/p,
                   int(applies),near)


def arg(x):
    return atan2(x.imag,x.real)


def turns(products,p,l,shift):
    steps = []
    for k in range(p):
        for r,v in enumerate(products):
            i = k-int(shift and r<l//4)
            steps.append(v[(i+1)%p]*v[i].conjugate())
    lifted = [arg(steps[0])]
    for a,b in zip(steps,steps[1:]):
        lifted.append(lifted[-1]+arg(b/a))
    values = [sum(lifted[r::l])/(2*pi) for r in range(l)]
    assert all(abs(t-round(t))<1e-8 for t in values)
    return [round(t)%p for t in values]


def controls():
    for state,(p,l,rho,start,v,w) in CASES.items():
        coeff = [(n,c) for n,c in enumerate(v,start) if c]
        scale = sum(int((c*c.conjugate()).real) for n,c in coeff)
        ratio = Q(sum(n*n*int((c*c.conjugate()).real) for n,c in coeff),scale)/rho
        assert ratio<((p+1)//2)**2 and p*l>=256*ratio
        width = pi/(l*p)
        d = 2*pi/p
        # Angular and bin-mean factors for u(ref) conj(u(k)).
        pairs = []
        for m,a in coeff:
            for n,b in coeff:
                z = a*b.conjugate()/scale
                y = (m-n)*width
                pairs.append((m-n,n,z,sin(y)/y if y else 1))
        for name,h in [("120",Q(3,2)),("60",Q(1,2)),("small",Q(1,2*p))]:
            eps = rho*h*Q(3,8*p)
            products = []
            worst = phase = 0
            for r in range(l):
                # Add only the Fourier transform of the signed measurement
                # errors. The ideal products come from integrating the input.
                x = (2*r+1)*width+(d if r<l//4 else 0)
                errors = []
                for j in range(p):
                    signs = [1 if ((r+1+s)*j+r+1+3*s)%7<3 else -1 for s in (0,1,2)]
                    a,b,c = signs
                    err = complex((2*a-b-c)/(4*h),(c-b)/(4*sqrt(h*(2-h))))
                    errors.append(err*float(eps))
                group = [1]
                for k in range(1,p):
                    noise = sum(t*rect(1,-d*k*j) for j,t in enumerate(errors))
                    noise *= rect(1,pi*k*(k-p)/p)
                    center = mean = 0
                    for diff,n,c,weight in pairs:
                        value = c*rect(1,diff*x-n*k*d)
                        center += value
                        mean += value*weight
                    assert abs(mean-center)<abs(center)/5
                    z = mean+noise
                    worst = max(worst,abs(z-center)/abs(center))
                    phase = max(phase,abs(arg(center/z)))
                    group.append(z.conjugate())
                products.append(group)
            assert worst<23/40 and phase<pi/5
            assert set(turns(products,p,l,True))=={w%p}
            misses = sum(k!=w%p for k in turns(products,p,l,False))
            yield (state,name,p,l,eps,f"{worst:.6f}",f"{phase:.6f}",w,0,misses)


def verify(name,fields,expected):
    count = 0
    with (HERE/(name+".csv")).open() as stream:
        table = csv.reader(stream)
        assert next(table)==fields.split()
        for row,want in zip(table,expected,strict=True):
            assert row==list(map(str,want)),(name,row,want)
            count += 1
    return count


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    a = verify("designs","P angle h slope energy epsilon cancel applicable near",designs())
    b = verify("controls","state angle P L epsilon relative phase W misses raw_misses",controls())
    if "--details" in sys.argv:
        print(f"{a} phase settings, {b} full-bin reconstructions")
    print("240 verified")
