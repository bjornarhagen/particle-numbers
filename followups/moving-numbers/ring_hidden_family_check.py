"""A second associativity test and exact class-labelled donor kernels."""
from itertools import product
from fractions import Fraction as F
from ring_hidden_family import family, CLASSES


def check(s,p):
    t = family(s)
    # For a commutative table the multiplication operators must commute.
    matrices = []
    for row in t:
        matrices.append([[int(240*w) for w in r] for r in row])
    assert all(sum(row)==240 for m in matrices for row in m)
    def mult(a,b):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
    assert all(mult(a,b)==mult(b,a) for a,b in product(matrices,repeat=2))
    kernels = {}
    for x,y in product(range(5),repeat=2):
        out = [0]*6
        for z,w in enumerate(t[x][y]):
            match = [i for i,c in enumerate((x,y)) if z==c]
            out[2+CLASSES[z]] += w*(1-p if match else 1)
            for i in match:
                out[i] += w*p/len(match)
        assert min(out)>=0 and sum(out)==1
        assert kernels.setdefault((CLASSES[x],CLASSES[y]),out)==out
    return kernels


if __name__ == "__main__":
    for p in (F(1),F(2,7),F(0)):
        a = check(0,p)
        for s in (-3,1,2,3):
            assert a==check(s,p)
    print("operator commutation and full conditional class kernels checked")
