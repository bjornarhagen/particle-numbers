"""Exact search over pooled linear preparations costing up to nine input weights."""
from itertools import product
from blind_comparison import BINARY, mul
from three_readings import det
from one_view import weight
E=BINARY[0]

# Each single monomial has price weight and output directions I and B.
def atoms():
    rows={}
    for i,j in product(range(4),repeat=2):
        M=[mul(mul(E[i],x),E[j]) for x in E]
        name='IABC'[i]+'X'+'IABC'[j]
        r=(weight(E[i])*weight(E[j]),tuple(x[0] for x in M),tuple(x[2] for x in M))
        rows.setdefault(r,name)
    return rows
A=atoms()
def combos(maxw):
    # Single products with the same price, I and B actions are equivalent here.
    small=tuple(sorted(A))
    def build(start,w,ii,bb,terms):
        if terms:
            yield w,ii,bb,terms
        for idx in range(start,len(small)):
            price,u,v=small[idx]
            if price+w>maxw:break
            yield from build(idx,price+w,tuple(x+y for x,y in zip(ii,u)),tuple(x+y for x,y in zip(bb,v)),terms+(A[small[idx]],))
    D={}
    for w,ii,bb,terms in build(0,0,(0,)*4,(0,)*4,()):
        for use in (False,True):
            if use and any(x%2 for x in bb):continue
            f=tuple(x+(y//2 if use else 0) for x,y in zip(ii,bb))
            if not any(f):continue
            row=tuple(w*weight(x)-z for x,z in zip(E,f))
            D.setdefault((w,f,row),(terms,use))
    return D
def balanced(D,budget):
    items=sorted(D)
    def go(start,w,path):
        left=4-len(path)
        if not left:
            if len(set(map(sum,zip(*(z[1] for z in path)))))==1 and det([z[2] for z in path]):
                yield path
            return
        for idx in range(start,len(items)):
            z=items[idx]
            if w+left*z[0]>budget:break
            yield from go(idx+1,w+z[0],path+(z,))
    yield from go(0,0,())


if __name__=="__main__":
    for price in range(4,10):
        D=combos(price-3)
        wins=list(balanced(D,price))
        assert bool(wins)==(price==9)
        print("price, individual rows, full designs",price,len(D),len(wins))
    assert len(wins)==16
    chosen={(1,(1,0,0,0)),(2,(0,2,0,0)),(2,(2,0,1,0)),(4,(0,1,2,3))}
    assert any({(w,c) for w,c,r in m}==chosen for m in wins)
    print("first minimum",[(D[x],x[1]) for x in wins[0]])
