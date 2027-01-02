"""Remove forbidden outcomes by an invertible, mass-preserving change of basis."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family, associative
from ring_four_signatures import averages, point, donor


def perturb(s,e):
    a,n = family(s),range(5)
    def name(i):
        if i in (1,2):
            return (0,(1-e)*(i==1),(1-e)*(i==2),e/2,e/2)
        return point(5,i)
    def row(i,j):
        u,x,y,g,h = [sum(r*t*a[k][l][z] for k,r in enumerate(name(i))
                          for l,t in enumerate(name(j))) for z in n]
        loss = (x+y)*e/(2*(1-e))
        return u,x/(1-e),y/(1-e),g-loss,h-loss
    return [[row(i,j) for j in n] for i in n]


if __name__=="__main__":
    for e in (F(0),F(1,10),F(1,100),F(1,1000)):
        a,b = [perturb(s,e) for s in (0,1)]
        for t in (a,b):
            assert associative(t)
            for i,j in product(range(5),repeat=2):
                assert sum(t[i][j])==1 and t[i][j]==t[j][i]
                if i*j and e:
                    assert min(t[i][j])>0
                assert donor(a,1,i,j)==donor(b,1,i,j)
        gap = averages(b,1,3,4,1)[0]-averages(a,1,3,4,1)[0]
        c = e/2+7*e*e/(40*(1-e))
        assert gap==(c+e/5)/(40*(1-e))
        print("change, four-particle signal",e,gap,float(gap))
