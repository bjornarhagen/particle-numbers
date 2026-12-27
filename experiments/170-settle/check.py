"""Audit continuum stationary identities, bounds, rates and controls."""
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
PI = F(25,8),F(22,7)
WALL = F(939,1000)


def read(name,header):
    with (HERE/(name+".csv")).open() as stream:
        table = csv.reader(stream)
        assert next(table)==header.split()
        yield from table


def identities():
    # Polynomial checks by interpolation. The stress comparison and
    # minimum-radius inequality are cubic in a² and b² after clearing.
    for x,y in product(range(4),repeat=2):
        z = x*y*(2-x-y)  # 2*j²
        assert (y-x)*z==x*y*((1-x)**2-(1-y)**2)
        assert z-2*x*x*(1-x)==x*(y-x)*(2-2*x-y)
        assert 2*z-x*y*y==x*y*(4-2*x-3*y)
    # Each expression has degree at most four in each argument.
    for r in range(5):
        assert 3*(1-r*r)**2-(2-3*r+r**3)==(1-r)**2*(3*r*r+5*r+1)
    for a,b,ax,bx,k,r in product(range(-2,3),repeat=6):
        v2 = a*a+b*b
        w2 = 2*r*a+v2
        # Four times the energy above the unperturbed twist. Here
        # 1-r² is replaced with k² before the expansion.
        left = 2*((ax-k*b)**2+(bx+k*(r+a))**2-k*k*r*r)+(k*k-w2)**2-k**4
        cross = (r+a)*bx-b*ax
        right = 2*(ax*ax+bx*bx)+4*k*cross+4*r*r*a*a+4*r*a*v2+v2**2
        assert left==right
        # cross−2a*b_x = (r*b−a*b)_x.
        assert cross-2*a*bx==r*bx-ax*b-a*bx
        assert (r*a+v2)*w2==2*r*r*a*a+3*r*a*v2+v2**2
        assert 16*k*k*a*a+bx*bx-8*k*a*bx==(4*k*a-bx)**2
    # For each Fourier mode of spatial frequency k, twice the
    # derivative of the corrected quadratic energy J.
    for y,v,g,k,f in product((-1,0,1),repeat=5):
        x = v*v+(1+k*k)*y*y
        accel = f-g*v-(1+k*k)*y
        lhs = 2*v*accel+2*(1+k*k)*y*v+g*(v*v+y*accel)+g*g*y*v
        assert lhs==-g*x+f*(2*v+g*y)
        # With zeta=(y,v), zeta_t=k*(-v,y), |M|=g, |M|_t=f.
        dx,dy = -k*v,k*y
        assert dx*(f*y+g*dx)+dy*(f*v+g*dy)==g*(dx**2+dy**2)
        assert dx*y+dy*v==0


def audit_bounds():
    # pi/4 = atan(1/2)+atan(1/3). The lower sums end in a negative term.
    assert F(1,2)+F(1,3)==1-F(1,6)
    low = 4*sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for d in (2,3) for j in range(4))
    # pi < 22/7 since the integral of t^4(1-t)^4/(1+t²) is positive.
    q = [4,0,-4,0,5,-4,1]
    assert sum(F(c,j+1) for j,c in enumerate(q))==PI[1]
    poly = [-4]+[0]*8
    for j,c in enumerate(q):
        poly[j] += c
        poly[j+2] += c
    assert poly==[0,0,0,0,1,-4,6,-4,1]
    root_lo,root_hi = F(7071,5000),F(283,200)
    a,b = F(19,20),F(24,25)
    grid = (F(1,2),F(4,5),F(9,10),a)
    rect = sum((v-u)/(1-v**2) for u,v in zip((F(0),)+grid,grid))
    d = F(1,24)
    tests = {
        "pi_lower":(PI[0],low),"pi_bracket":PI,
        "sqrt_lower":(root_lo**2,2),"sqrt_upper":(2,root_hi**2),
        "large":(WALL,a*root_lo*(1-a*a/3)),
        "rectangles":(rect,3),"reserve":(4*root_hi,F(25,4)),
        "small":(WALL,2*root_lo/3),
        "maximum":(WALL,F(25,4)*(1-b*b)*(1+b*b)),
        "angular":(root_hi,F(25,16)*b*b),
        "radial":(WALL,b*root_lo*(1-b*b/3)),
        "frequency":(1-b*b,F(1,10)),"poincare":(1,F(175,44)**2),
        "transverse":(F(1,2),5*b*b-4),
        "delta_low":(F(1,8),F(1,4)-d),
        "delta_high":(1+4*F(1,10)+d*(1+d/4),2),
        "radial_derivative":(F(3,8),F(1,2)-3*d),
        "corrected_low":(F(1,16),F(1,8)-F(1,16)),
        "corrected_high":(F(33,16),3),
        "exponent":(F(1,8),F(3,24)),
    }
    for name,left,right,diff,ok,strict in read("bounds","test left right gap passes strict"):
        x,y = tests.pop(name)
        assert F(left)==x and F(right)==y and F(diff)==y-x
        assert x<=y and int(ok)==1 and int(strict)==(x<y)
    assert not tests


def frequency():
    table = read("sectors","L magnitude k_lo k_hi energy_lo energy_hi decision")
    for ring,count in (("8pi",4),("216",35)):
        active = []
        for m in range(count+1):
            tag,n,x,y,lo,hi,label = next(table)
            assert (tag,int(n))==(ring,m)
            widths = [8*pi if tag=="8pi" else 216 for pi in PI]
            freqs = [m*2*pi/L for L,pi in zip(widths,PI,strict=True)]
            assert [F(x),F(y)]==freqs
            if m==count:
                assert freqs[0]>=1 and not lo and not hi and label=="frequency"
                continue
            assert 0<=freqs[0]<=freqs[1]<1
            # Gradient plus potential give L(1−rho^4)/4 on a stationary state.
            a,b = [L*(1-(1-k**2)**2)/4 for L,k in zip(widths,freqs,strict=True)]
            assert a==F(lo)<=F(hi)==b
            if b<=WALL:
                active.append(m)
                assert label=="allowed" and freqs[1]**2<F(1,10)
            else:
                assert a>WALL and label=="energy"
        print("170",ring,"allowed magnitudes",active)
    assert next(table,None) is None


def rates(details):
    table = read("rates","L gamma P_lo P_hi rate_lo rate_hi")
    for name,damping in (("8pi",F(1,2)),("216",F(160))):
        tag,g,p,q,lo,hi = next(table)
        assert (tag,F(g))==(name,damping)
        freq = [F(1,4) if name=="8pi" else t/108 for t in PI]
        assert [F(q),F(p)]==[1/k**2 for k in freq]
        rates = [min(damping/32,k*k/(128*(1+damping))) for k in freq]
        assert [F(lo),F(hi)]==rates and 0<F(lo)<=F(hi)
        if details:
            print(name,"norm rate",F(lo),"through",F(hi))
    assert next(table,None) is None


def controls(details):
    w = F(1,10)
    r = F(101,100)
    assert -w*w==1-r
    undamped = 8*PI[1]*(r*w*w/2+(1-r)**2/4)
    # Perturbed Fourier modes 2,3,4. The old mode 3 is unchanged
    # with squared magnitude 7/16. The velocities are zero.
    rho2 = F(7,16)
    a,b = F(7,200),F(-5,200)
    gradient = (a*a/4+b*b)/2
    potential = ((1-rho2-a*a-b*b)**2-(1-rho2)**2
                 +2*rho2*(a+b)**2+2*(a*b)**2)/4
    delta = gradient+potential
    tests = {
        "weaker":(F(25,16)*F(361,400),F(7071,5000)),
        "undamped":(undamped,WALL),
        "fixed_phase":(0,4),
        "perturbation":((abs(a)+abs(b))**2,rho2),
        "energy_change_per_length":(delta,0),
    }
    for tag,x,y in read("controls","test smaller larger"):
        lower,upper = tests.pop(tag)
        assert F(x)==lower<upper==F(y)
        if details:
            print("control",tag,x,y)
    assert not tests


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    details = "--details" in sys.argv
    identities()
    audit_bounds()
    frequency()
    rates(details)
    controls(details)
    print("170 algebra, rational bounds, rates and controls checked")
