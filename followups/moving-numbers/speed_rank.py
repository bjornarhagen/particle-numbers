"""Rank certificate for weak speed variation on any open strength interval."""
from fractions import Fraction as Q
from math import lcm


def det(m):
    value=Q(1)
    for j in range(len(m)):
        k=next(i for i in range(j,len(m)) if m[i][j])
        if k!=j:
            value=-value
            m[j],m[k]=m[k],m[j]
        d=m[j][j]
        value*=d
        for i in range(j+1,len(m)):
            coef=m[i][j]/d
            m[i]=[v-coef*w for v,w in zip(m[i],m[j])]
    return value


def matrix(x):
    basis=[[Q(i==j) for j in range(3)] for i in range(3)]
    for i in range(5):
        basis.append([-2*a-b for a,b in zip(basis[i],basis[i+1])])
    return [[t]+[t*a for a in w]+w+[Q(1)] for t,w in zip(x,basis)]


if __name__=="__main__":
    values=[]
    for start in (1,5,100,10000):
        x=[start+Q(i,2) for i in range(8)]
        shifts=[2/a for a in x]
        step=Q(1,lcm(*(q.denominator for q in shifts)))
        assert all((q/step).denominator==1 for q in shifts)
        assert sum(shifts)<Q(16,start)
        values.append(det(matrix(x)))
        print(start,"determinant",values[-1],"step",step)
    assert len(set(values))==1 and values[0]!=0
