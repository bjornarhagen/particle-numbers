"""The measured third-order launch family is not closed under copying samples."""
from fractions import Fraction as Q
from triples import launch, matrix, dot
from moments import response, at, phi


def endpoints(a,b):
    f,g = launch(a,1,-1), launch(b,1,1)
    assert all(at(p,t)==0 for p in (f,g) for t in (0,1))
    u,v = response(f,g)
    assert matrix[-1][0]==0
    return dot(v,matrix[-1])


if __name__ == "__main__":
    for w in ((1,0,0),(0,1,0),(1,1,1)):
        fourth = endpoints(w,w)
        e = Q(1,16)
        rem = Q(43,10**7)*e**6
        print("input, fourth coefficient, interval at last point",w,fourth,
              f"{float(fourth*e**4-rem):.8g}", f"{float(fourth*e**4+rem):.8g}")
        if w==(1,0,0):
            assert abs(fourth)*e**4 > rem
