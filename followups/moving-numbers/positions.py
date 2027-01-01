"""Position-only recording. Every measurement is a weighted sum of site positions."""
from itertools import product
from fractions import Fraction as Q

from bounded import edge_kick
from polynomial import UNIT, prepare, encode


def integrals(a,b,degree,capacity,step=UNIT,drift=0):
    assert max(len(a),len(b))<=degree+1 and max(sum(a),sum(b))<=capacity
    d=2*degree+4
    r=encode(a,-1,d)
    l=encode(b,1,d)
    end=d+2*degree+2*capacity+3
    w=end+2*degree+4
    p,x=[[v//UNIT*step for v in prepare(w,r,l,t)] for t in (-1,0)]
    v=[b-a+drift for a,b in zip(p,x)]
    sites=range(w-1,w+2*degree+2)
    total=[0]*len(sites)
    alternating=[0]*len(sites)
    for t in range(end+1):
        # The observer sees positions. It does not receive forces.
        for k,i in enumerate(sites):
            total[k]+=x[i]
            alternating[k]+=x[i]*(-1)**t
        for i in range(len(x)-1):
            f=edge_kick(x[i+1]-x[i],24,20)
            v[i]+=f
            v[i+1]-=f
        for i,u in enumerate(v):
            x[i]+=u
    def gaps(z):
        return [Q(y-x,UNIT) for x,y in zip(z,z[1:])]
    return gaps(total),gaps(alternating)


def coefficients(row):
    return [(u-row[0])/2 for u in row[1:]]


def marker(word,degree):
    return list(word)+[0]*(2*degree+1-len(word))+[1]


def both(a,b,degree,capacity):
    k=2*degree+1
    row,_=integrals(marker(a,degree),marker(b,degree),k,capacity+1)
    c=coefficients(row)
    assert c[2*k]==1 and all(q.denominator==1 and q>=0 for q in c)
    return list(map(int,c[k:k+degree+1])),list(map(int,c[:k]))

def main():
    for a,b in ((0,0),(1,0),(1,1),(3,5),(4,7)):
        row,alt=integrals([a],[b],0,8)
        assert row[0]==a+b and coefficients(row)==[a*b]
        print("counts",a,b,"reference and center",list(map(int,row)),"alternating",list(map(int,alt)))
    seq=list(product(range(3),repeat=2))
    for p,q in product(seq,repeat=2):
        s,m=both(p,q,1,4)
        assert s==[p[0]+q[0],p[1]+q[1]]
        assert m==[p[0]*q[0],p[0]*q[1]+p[1]*q[0],p[1]*q[1]]
        assert integrals(p,q,1,4,drift=101)==integrals(p,q,1,4)
    print("position-only combinations",len(seq)**2,"and common velocity shifts")
    for step in [8079,8080,8081]:
        row,_=integrals([3],[5],0,8,step=step)
        print("prepared unit",step,"received",str(row[0]),str(coefficients(row)[0]))


if __name__=="__main__":
    main()
