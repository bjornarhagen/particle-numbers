"""The two positive constructions and an invertible counterexample."""
from balanced_experiments import coefficients, obstruction, W
from one_view_search import dot


if __name__=="__main__":
    for M in (((2,0,1,0),(0,2,0,1),(1,0,2,3),(0,1,3,2)),
              ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,2,3,10))):
        w=W if M[0][0]==2 else (1,6,6,15)
        h=(1,1,1,1) if w==W else (2,6,3,3)
        k=3 if w==W else 2
        assert tuple(dot(h,c) for c in zip(*M))==tuple(k*x for x in w)
        print("positive coefficients",h)
    M=((1,0,0,0),(1,1,0,0),(0,0,1,0),(0,0,0,1))
    x,y=obstruction(M,coefficients(M))
    assert dot(W,x)==dot(W,y) and all(dot(r,x)<=dot(r,y) for r in M)
    print("prefix obstruction",x,y)
