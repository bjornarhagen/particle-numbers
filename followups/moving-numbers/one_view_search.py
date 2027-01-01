"""Filter all 45 unordered choices before searching left and right stocks."""
from itertools import combinations, product
from functools import lru_cache
from blind_comparison import BINARY, I, mul, plus
from one_view import weight
from no_orientation import cells, children
from three_readings import det


def screen(mask,copies=2,seed=I):
    @lru_cache(None)
    def ends(x):
        ys=children(mask,x)
        if not ys:
            return {weight(x)}
        return set.union(*(ends(y) for y in ys))
    def signal(x):
        h=plus(tuple(copies*z for z in x),seed)
        return {weight(h)-v for v in ends(h)}
    obs=[signal(x) for x in BINARY[0]]
    if any(len(s)!=1 for s in obs):
        return
    row=tuple(next(iter(s)) for s in obs)
    if row[2]==row[3]:
        return
    for x in product(range(3),repeat=4):
        if signal(x)!={dot(row,x)}:
            return
    return row


def dot(r,x):
    return sum(a*b for a,b in zip(r,x))


def stock_rows(row):
    rows={}
    for i,j in product(range(4),repeat=2):
        a,b=BINARY[0][i],BINARY[0][j]
        v=tuple(dot(row,mul(mul(a,e),b)) for e in BINARY[0])
        rows.setdefault(v,[]).append((i,j))
    return rows


def balance(R):
    d=det(R)
    if not d:
        return None
    w=(1,1,2,2)
    coeffs=tuple(det(R[:i]+(w,)+R[i+1:]) for i in range(4))
    if all(x*d>0 for x in coeffs):
        return coeffs


if __name__=="__main__":
    n=0
    for k in combinations(cells,2):
        row=screen(set(k))
        if row:
            n+=1
            S=stock_rows(row)
            sets=list(combinations(S,4))
            independent=sum(det(R)!=0 for R in sets)
            positive=[R for R in sets if balance(R)]
            flat=sum(len(set(balance(R)))==1 for R in positive)
            print("cells, row, distinct, possible, invertible, balanced, equal",
                  k,row,len(S),len(sets),independent,len(positive),flat)
    print("passing masks",n)
