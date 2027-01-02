"""A continuous family of distinct five-light tables with identical weight histories."""
from itertools import product,permutations
from fractions import Fraction as F
from ring_four_signatures import point, donor

CLASSES = (0,1,1,2,3)


def family(s):
    s = F(s)
    assert -F(7,2)<=s<=F(7,2)
    def row(x,y):
        if x>y:
            return row(y,x)
        if x==0:
            return point(5,y)
        i,j = (1 if x%2 else -1),(1 if y%2 else -1)
        if y<=2:
            u = (40,0,0,100,100)
        elif x<=2:
            u = (20,60-24*i,60+24*i,50,50)
        else:
            h = 12*s*i*j
            u = (34,42+h,42-h,61-24*(i+j),61+24*(i+j))
        return tuple(F(a,240) for a in u)
    return tuple(tuple(row(x,y) for y in range(5)) for x in range(5))


def associative(t):
    n = range(len(t))
    return all(sum(t[x][y][i]*t[i][z][u] for i in n) ==
               sum(t[y][z][i]*t[x][i][u] for i in n) for x,y,z,u in product(n,repeat=4))


def observable(t,classes):
    result = {}
    for x,y in product(range(len(t)),repeat=2):
        key = classes[x],classes[y]
        mass = tuple(sum(w for k,w in enumerate(t[x][y]) if classes[k]==j)
                     for j in range(1+max(classes)))
        v = mass,donor(t,1,x,y),donor(t,1,y,x)
        assert result.setdefault(key,v)==v
    return result


def same_up_to_names(a,b):
    n = range(len(a))
    return any(all(a[x][y][z]==b[h[x]][h[y]][h[z]] for x,y,z in product(n,repeat=3))
               for h in permutations(n))


if __name__ == "__main__":
    for s in (-F(7,2),0,1,F(7,2)):
        t = family(s)
        assert associative(t)
        assert all(t[i][j]==t[j][i] and sum(t[i][j])==1 and min(t[i][j])>=0
                   for i,j in product(range(5),repeat=2))
        assert all(all(any(col) for col in zip(*row)) for row in t)
        assert observable(t,CLASSES)==observable(family(0),CLASSES)
        print("parameter",s,"associativity, mixing and output classes checked")
    assert not same_up_to_names(family(0),family(1))
    assert same_up_to_names(family(-1),family(1))
