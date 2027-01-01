"""Independent group field on a diamond grid. Raw matrix entries, exact arithmetic."""
from fractions import Fraction as Q


def mul(x,y):
    return tuple(tuple(sum(a*b for a,b in zip(r,c)) for c in zip(*y)) for r in x)


def inverse(x):
    return tuple(zip(*x))


def rot(i,j,c,s):
    m=[[int(a==b) for b in range(5)] for a in range(5)]
    m[i][i]=m[j][j]=c
    m[j][i]=s
    m[i][j]=-s
    return tuple(map(tuple,m))


I=rot(0,1,1,0)
A1=rot(0,1,Q(3,5),Q(4,5))
A2=mul(rot(0,2,Q(-5,13),Q(12,13)),A1)
A3=mul(rot(0,3,0,1),A2)
def A(z):
    return I if z<3 else A1 if z<7 else A2 if z<11 else A3
def B(z):
    return rot(4,0,Q(7,25),Q(24,25)) if -2<=z<=0 else I
def direct(x,t):
    return mul(A(x+t),B(x-t))
old,now=[{x:direct(x,t) for x in range(-20,31)} for t in (-1,0)]
n=0
for t in range(1,9):
    new={}
    for x in range(-20+t,31-t):
        new[x]=mul(mul(now[x+1],inverse(old[x])),now[x-1])
        assert new[x]==direct(x,t)
        assert mul(inverse(new[x]),new[x])==I
        n+=1
    old,now=now,new
    if t in [1,2,4,6]:
        gain=[Q(1),Q(3,5),Q(-3,13),Q(0)][[1,2,4,6].index(t)]
        assert now[t][0][4]==Q(24,25)*gain
        print("tick and matrix entry",t,str(now[t][0][4]))
print("diamond identities and orthogonality",n)
# The cumulative frame before a meeting already knows the preceding rotations.
assert direct(8,0)==A2
