"""Check the stochastic simulation of a processed label by one raw label."""
from fractions import Fraction as Q
from weight_cost import SIX
from whole_word import packet


if __name__=="__main__":
    t=17
    tested=0
    for u in SIX[0]:
        for v in SIX[0]:
            z=[packet(SIX,packet(SIX,(2,a,t-a,3),u),packet(SIX,v,(2,a,t-a,3))) for a in range(t+1)]
            for cols in ((0,1,2,3),(1,2)):
                def law(x):
                    return [Q(x[j],sum(x[i] for i in cols)) for j in cols]
                lo,hi=law(z[0]),law(z[-1])
                for j,x in enumerate(z):
                    expected=[((t-j)*l+j*h)/t for l,h in zip(lo,hi)]
                    assert expected==law(x)
                    tested+=1
    print("exact sample-law comparisons",tested)
