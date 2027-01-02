"""In a deterministic finite monoid every nonzero nonnegative character value is one."""
from itertools import product
from ring_four_signatures import point
from ring_unique_count import check, respects


if __name__=="__main__":
    count = only = 0
    n = range(4)
    for a,b,c,d,e,f in product(n,repeat=6):
        u = [[0,1,2,3],[1,a,b,c],[2,b,d,e],[3,c,e,f]]
        if any(u[u[i][j]][k]!=u[i][u[j][k]] for i,j,k in product(n,repeat=3)):
            continue
        t = [[point(4,x) for x in row] for row in u]
        copies = sum(respects(t,(1,)+v) for v in product((0,1),repeat=3))
        assert check(t)==(copies==1)
        count += 1
        only += copies==1
    print("four-name deterministic tables",count,"with unique count",only)
