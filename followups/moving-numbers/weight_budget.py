"""Bound all three linear rows for a fixed capacity and its rescalings."""
from fractions import Fraction as Q
from triples import weights
from tail import certify


def norms(row):
    return sum(map(abs,row))


def gains():
    # Rows below are coefficients of N²/epsilon² and N²/epsilon⁴.
    weak = [[Q(0)]*5,
            [-14*1536*x for x in weights[4]],
            [196*512*x+392*1536*y for x,y in zip(weights[3],weights[4])]]
    strong = (1,-28,385)
    return [(Q(225,4)*abs(z)*16*norms(weights[0]),Q(225,4)*norms(w))
            for z,w in zip(strong,weak)]


if __name__ == "__main__":
    c,it = certify(16,2)
    assert c < Q(43,10**7)
    for a,b in gains():
        assert a+b < 44*10**8
        print("row bounds, second and fourth power",f"{float(a):.6g}",f"{float(b):.6g}")
    # e=1/(300N), |M| and |N_gate| <= 2/15.
    error = (Q(385,48)*Q(2,15)**2+44*10**8*Q(43,10**7))/300**2
    extra = (Q(1,2)-error)/(44*10**8*300**4)
    assert error<Q(22,100) and extra>Q(8,10**21)
    print("coarse error, extra raw tolerance at N=1",f"{float(error):.6g}",f"{float(extra):.6g}")
