"""Find the closest A/B difference records by direct evaluation of place values."""
from itertools import product


if __name__=="__main__":
    for t in range(2,6):
        n=10
        vals=sorted(sum(c*t**i*(t-1)**(n-1-i) for i,c in enumerate(s)) for s in product((-1,1),repeat=n))
        gap=min(y-x for x,y in zip(vals,vals[1:]))
        assert gap>0 and vals[-1]==t**n-(t-1)**n
        print("added identities, min h gap, max h",t,gap,vals[-1])
