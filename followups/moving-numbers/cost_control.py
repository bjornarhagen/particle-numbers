"""Check the finite minimum by direct substitution at three scalar values."""
from itertools import product
from weight_cost import SIX
from whole_word import packet


def alternative(W,k,target):
    for n in range(3,W):
        if n**(k-1)>target:
            break
        for r in range(1,W*(W-n)+1):
            if n*(n+r)>target:
                break
            for Z in range(1,W*(W-n)//r+1):
                m=W*(W-n)-r*Z
                if m+n*(m+n+r)>target:
                    continue
                possible=[(s,(s*s-n*s-m)//r) for s in range(1-n,n)
                          if s and (s*s-n*s-m)%r==0]
                for (p,u),(q,v) in product(possible,repeat=2):
                    if p>=q or p==-q or abs(p)+abs(q)>n:
                        continue
                    for d in range(W+1):
                        # p*u - W*Z = b*(p-W) + d*(u-Z)
                        num=W*Z-p*u+d*(u-Z)
                        if num%(W-p):
                            continue
                        b=num//(W-p)
                        a=W*Z-b*W-d*Z
                        if a<0 or b<max(abs(u),abs(v)) or q*v!=a+b*q+d*v:
                            continue
                        x,y,z=1,0,0
                        for _ in range(k):
                            x,y,z=m*y+a*z,x+y*n+b*z,r*y+d*z
                        if x+y+z<=target:
                            yield W,x+y+z


if __name__=="__main__":
    I,A,B,C=SIX[0]
    x=I
    for k in range(1,30):
        x=packet(SIX,x,A)
        assert 21*sum(x)==3*6**k+7*2**k+11*(-1)**k
        if 3<=k<=8:
            wins=[]
            for W in range(6,34):
                if W**(k-1)<=(W-3)*sum(x):
                    wins.extend(alternative(W,k,sum(x)))
            assert wins==[(6,sum(x))]
            print("k and minima",k,wins)
    assert 3**9*7**9>4*(3**9+6)*6**9
