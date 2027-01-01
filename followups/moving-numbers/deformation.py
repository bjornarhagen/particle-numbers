"""A pulse missed by all three moments, with a rigorously nonzero fourth-order signal."""
from fractions import Fraction as Q
from moments import area, at, info, lin, mul, phi, prim, response, spatial


u = [-Q(1,2),1]
g = mul(phi,lin([1,-Q(1,12)],[mul(u,u,u),u]))
h = mul(phi,[Q(1,4)])


if __name__ == "__main__":
    assert area(phi,u,u,u,u)/area(phi,u,u)==Q(1,12)
    m,x,v,b,c = info(g,0)
    assert (m,x,v,c)==(0,0,0,0) and b
    lead,w = response(g,h)
    assert lead == 0 and w==(0,-area(h)*b/128,0,0,0)
    edge = at(lin(w,spatial(phi)),1)
    print("first three moments",m,x,v,"cubic",c,"primitive overlap",b)
    print("coefficient at s=1",edge,float(edge))
    print("moment 3",area(g,u,u,u))
    for r in (1024,2048,4096,8192,16384):
        e = Q(1,r)
        margin = abs(edge)*e**4-Q(43,10**7)*e**6
        if r >= 2048:
            assert margin > 0
        print("inverse coupling and margin",r,float(margin))
