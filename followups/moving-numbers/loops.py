"""The same signed area and the same loop area need not give the same answer."""
from fractions import Fraction as Q
from itertools import permutations
from spins import add, scale, cross, dot, cell


X,Y,Z = (1,0,0),(0,1,0),(0,0,1)
axes = dict(x=X,y=Y,X=scale(-1,X),Y=scale(-1,Y))


def area(word):
    s = (0,0,0)
    twice = 0
    for letter in word:
        a = axes[letter]
        twice += cross(s,a)[2]
        s = add(s,a)
    assert s == (0,0,0)
    return Q(twice,2)


def weak(word):
    b = X
    for letter in word:
        a = axes[letter]
        b = add(cross(a,b),scale(dot(a,b),a))
    return b


def finite(word):
    b = scale(Q(1,100),X)
    for letter in word:
        _, b = cell(axes[letter],b,Q(2))
    return scale(100,b)


if __name__ == "__main__":
    for word in ("xyYX","xyXY","yXYx"):
        b = finite(word)
        print(word,area(word),weak(word),*(f"{float(x):.6f}" for x in b))
    for word in permutations("xyXY"):
        b = finite(word)
        assert dot(b,b) == 1
        assert dot(b,weak(word))>Q(99,100)
        assert (area(word)==0) == (b==X)
    assert area("xyXY")==area("yXYx")==1
    assert weak("xyXY") == (0,-1,0) and weak("yXYx") == (0,0,-1)
