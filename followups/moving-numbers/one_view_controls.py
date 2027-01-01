"""Direct positive integer balance checks, plus a preparation sensitivity sweep."""
from itertools import combinations
from one_view_search import balance, cells, stock_rows, screen
from blind_comparison import I, A, B, C, ZERO
from three_readings import det


if __name__=="__main__":
    rows=stock_rows((2,0,1,0))
    clean=0
    for m in combinations(rows,4):
        if not det(m):
            continue
        exact=balance(m)
        s=tuple(map(sum,zip(*m)))
        equal=(s==(s[0],s[0],2*s[0],2*s[0]))
        assert equal==(exact is not None and len(set(exact))==1)
        if equal:
            print("equal coefficients",m)
            clean+=1
    assert clean==4
    for copies in (1,2,3,4):
        print("copies, candidates by seed zero I A B C",copies,
              *(sum(screen(set(k),copies,f) is not None for k in combinations(cells,2))
                for f in (ZERO,I,A,B,C)))
