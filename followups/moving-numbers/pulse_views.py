"""Generate every subgroup by hand and compare the scalar equations on each pulse."""
from pair_coverage import readers, profiles
from whole_word import FULL, ROWS


if __name__=="__main__":
    count=0
    for n in range(2,9):
        for m in profiles(n):
            H=next((d for d in range(1,n+1)
                    if n%d==0 and m==tuple(d if j%d==0 else 0 for j in range(n))),None)
            expected=set() if H is None else {tuple(H if j%H==i else 0 for j in range(n)) for i in range(H)}
            assert readers(m)==expected
            for v in expected:
                for w in ROWS[:3]:
                    for i,a in enumerate(v):
                        for j,b in enumerate(v):
                            for x,row in enumerate(FULL):
                                for y,z in enumerate(row):
                                    assert a*m[(j-i)%n]*sum(c*d for c,d in zip(w,z))==a*b*w[x]*w[y]
                                    count+=1
    print("site and species pair equations",count)
