"""Exact low-degree symmetric polynomial search using the grouping identity."""
from itertools import product


def candidates():
    grid=range(-2,3)
    for x,y,z,w,t in product(range(-1,2),repeat=5):
        def law(a,b):
            return x*(a+b)+y*a*b+z*(a*a+b*b)+w*a*b*(a+b)+t*a*a*b*b
        if all(law(a,law(a,b))==law(law(a,a),b) for a,b in product(grid,repeat=2)):
            yield x,y,z,w,t


if __name__=="__main__":
    survivors=list(candidates())
    expected=[(i,j,0,0,0) for i,j in product((0,1),(-1,0,1))]
    assert survivors==expected
    print("of 243 symmetric laws, survivors",survivors)
    # A translated shear produces the second branch with an adjustable scale.
    for a,b,g in product(range(-4,5),repeat=3):
        u,v=0,0
        u,v=u+a,v+a
        v+=b*(1+g*u)
        assert v==a+b+g*a*b and 1+g*v==(1+g*a)*(1+g*b)
    print("translated shear examples",9**3)
