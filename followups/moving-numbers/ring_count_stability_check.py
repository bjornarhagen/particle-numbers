"""Check the rare-return family separately, including a numerical probability bracket."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from ring_hidden_family import associative


if __name__=="__main__":
    e,x = (1,0),(0,1)
    for j in (0,1,2,6):
        p = F(1,10**j)
        t = ((e,x),(x,(p,1-p)))
        assert associative(t)
        v = (1,0)
        assert max(abs(v[i]*v[k]-sum(a*b for a,b in zip(t[i][k],v)))
                   for i in range(2) for k in range(2))==p
    with localcontext() as ctx:
        ctx.prec = 40
        r = Decimal("0.999999")
        assert r**4605168<Decimal("0.01")<r**4605167
    print("rare-return residuals and adjacent trial counts verified")
