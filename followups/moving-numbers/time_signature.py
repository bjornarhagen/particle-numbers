"""Small-time expansions and distinct laws on complete trees up to sibling swaps."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial
from order_time import cdf, mean


def leaf(heavy,r):
    return (1,tuple(F((-1)**j,factorial(j+1)) for j in range(r))) if heavy else (0,(F(1),)+(F(0),)*(r-1))


def join(x,y):
    a,f=x
    b,g=y
    order=a+b+1
    v=[]
    for j in range(len(f)):
        coeff=sum(f[k]*g[j-k] for k in range(j+1))
        v.append((coeff-(v[-1] if v else 0))/(order+j))
    return order,tuple(v)


def types(h,r):
    layer=[((i,),leaf(i,r)) for i in (0,1)]
    for _ in range(h):
        layer=[(a+b,join(x,y)) for (a,x),(b,y) in combinations_with_replacement(layer,2)]
    return layer


if __name__=="__main__":
    for h in range(1,6):
        layer=types(h,4)
        counts=[len({(k,t[:j]) for _,(k,t) in layer}) for j in range(1,5)]
        print(2**h,"classes",len(layer),"distinguished by 1..4 coefficients",*counts)
        assert counts[2]==len(layer)
        assert all(k==2**h-1+sum(w) for w,(k,t) in layer)
        if 2<=h<=4:
            estimates=[mean(cdf(w)) for w,_ in layer]
            print("distinct means",len(set(estimates)))
            gap,a,b=min((abs(x-y),i,j) for i,x in enumerate(estimates)
                        for j,y in enumerate(estimates[:i]) if sum(layer[i][0])==sum(layer[j][0]))
            print("closest same-count mean gap",float(gap),layer[a][0],layer[b][0])
