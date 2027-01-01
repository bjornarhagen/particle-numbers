"""Check the residual integer or residue and the terminal trit on small starts."""
from itertools import product
from no_orientation import masks, kind, children, rank


if __name__=="__main__":
    cases=0
    for m in masks():
        t=kind(m)
        if t=="mix":
            continue
        for x in product(range(4),repeat=4):
            _,_,b,c=x
            nexts=children(m,x)
            for y in nexts:
                _,_,d,e=y
                assert rank(x)==rank(y)+1
                if t=="one":
                    if (2,2) in m:
                        assert d+2*e==b+2*c
                    else:
                        assert 2*d+e==2*b+c
                elif t=="fixed":
                    assert (b,c)==(d,e)
                else:
                    assert (d-e-b+c)%3==0 and bool(b+c)==bool(d+e)
            if t=="trit" and b+c and not nexts:
                assert (b,c)==((1,1),(1,0),(0,1))[(b-c)%3]
            cases+=1
    print("unmixed checks",cases)
