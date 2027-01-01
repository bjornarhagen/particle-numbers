"""Finite-aperture and squared-amplitude optimization by exact integration."""
from fractions import Fraction as Q
from itertools import product


def linear(R,p,q,low):
    # height p+q*x above low
    def I(k):
        return (R**(k+1)-low**(k+1))/(k+1)
    return p*I(0)+q*I(1),p*I(1)+q*I(2),p*p*I(0)+2*p*q*I(1)+q*q*I(2)


for R in (Q(1,2),Q(1),Q(3)):
    for i in range(13):
        c=i/(24*R*R)
        m,x,E=linear(R,1/(2*R),c,-R)
        assert m==1 and E<=2/(3*R)
        assert x*x==(E-1/(2*R))*2*R**3/3
    for j in range(2,50):
        E=Q(j,3)/R
        h=4/(3*E)
        m,x,e=linear(R,2*(h-R)/h**2,2/h**2,R-h)
        assert m==1 and e==E and x==R-4/(9*E)
    print("R",str(R),"uniform center 0, transition",str(R/3),"energy",str(2/(3*R)))
print("exact extremizers integrated",3*(13+48))
R=Q(1)
for a,b in product((Q(1,2),Q(1),Q(5,2)),repeat=2):
    spread=R*(abs(a*a-a)+abs(b-b*b))
    scores=[]
    for x,y,z in product((-R,R),repeat=3):
        l,r=a*a*x+a*b*y+b*z,a*x+a*b*y+b*b*z
        center=(l+r)/2
        clip=lambda t:max(-1,min(1,t-center))
        scores.append(abs(clip(l)-clip(r)))
    assert max(scores)==min(2,spread)
print("ramp witnesses on nine scale pairs")
