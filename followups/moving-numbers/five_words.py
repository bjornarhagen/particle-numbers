"""Exact calibration and a conservative full-equation bound for five coefficients."""
from fractions import Fraction as Q
from math import factorial
from moments import area, mul, phi
from triples import inverse, nodes
from relative_series import shape
from sender_gap import envelope


def powers(side,d):
    a=[[Q(1)]]
    for j in range(d):
        a.append(mul(a[-1],[-Q(side,2),side]))
    return a


def basis(d):
    a=powers(1,2*d)
    return inverse([[area(phi,a[i+j])/factorial(i) for j in range(d+1)]
                    for i in range(d+1)])


def scale(B):
    # P(u)=sum b_j u^j, |u| <= 1/2. Use |phi'|<=4.
    b=[sum(map(abs,row)) for row in B]
    amp=sum(v/2**j for j,v in enumerate(b))
    slope=sum(j*v/2**(j-1) for j,v in enumerate(b) if j)
    return max(amp,(4*amp+slope)/5)


def transfer(d,samples):
    raw=inverse([[shape(s,k) for k in range(d+1)] for s in samples])
    # Upper bound on rows after multiplying by exp(-2t), factoring out lambda^-(d/2+1).
    return max(sum(Q(2**(i-k),factorial(i-k))*sum(map(abs,raw[k]))
                   for k in range(i+1)) for i in range(d+1))


if __name__=="__main__":
    V,_=envelope(k=0)
    assert V<Q(53,100)
    C=scale(basis(4))
    K=transfer(4,nodes)
    print("amplitude divisor at least",C,float(C))
    print("row norm coefficient",float(K))
    print("error coefficient",float(2*V*C**2*K*16**3))
    assert C<2000000 and K<670000
    gain=2000000**2*670000*16**3*10**120
    error=Q(106,100)*gain*Q(1,10**144)
    assert error<Q(12,1000)
    assert error+Q(gain,10**143)<Q(1,8)
    print("uniform gain at unit capacity",float(gain))
    print("bias, combined error with 1e-143 noise",float(error),float(error+Q(gain,10**143)))
