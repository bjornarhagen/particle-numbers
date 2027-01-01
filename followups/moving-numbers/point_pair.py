"""Bracket two different positive products with identical full-wave point measurements."""
from fractions import Fraction as Q
from moments import area, at, phi, prim
from simple_zero import F, mid
from sender_gap import envelope


M=area(phi)/4
J=at(prim(F),mid)
C=area(phi,phi,phi)/64


def difference(e,beta):
    # Compare broad h1=phi/4 with h2=phi(2t)/2 times (1+beta e²).
    # Divide out e⁴. The two launches have fixed g=phi/4.
    v=1+beta*e**2
    return (M*M*beta/16-M**4*(v+v**3-2)/1536
            -J*M*C*(v+4*v**3-2)/512)


if __name__=="__main__":
    assert J<0 and C>0 and M==Q(2,15)
    e=Q(1,4096)
    c,_=envelope(k=2)
    rad=Q(174,1000)*e*e
    assert c<Q(87,1000)
    beta0=3*J*C/(32*M)
    print("J, broad cubic, predicted beta, radius",J,C,float(beta0),float(rad))
    for beta in (2*beta0,beta0/2):
        d=difference(e,beta)
        assert abs(d)>rad and (d>0)==(beta==beta0/2)
        print("beta, scaled response difference, margin",float(beta),float(d),float(abs(d)-rad))
    print("strict product gap lower bound",float(abs(beta0)*M*M*e*e/2))
