"""Read nonnegative character values on fractional products by the terminal class."""
from fractions import Fraction as F
from itertools import product
from ring_unique_count import fractional
from ring_count_components import tensor, components


def mul(T,x,y):
    I = range(len(T))
    return [sum(x[i]*y[j]*T[i][j][k] for i in I for j in I if x[i]*y[j]) for k in I]


def row(T,a):
    return [F(c[a],1+(a==i)) for i,c in enumerate(T[a])]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def examples(q):
    # On the returning component (E,a), L_a has positive vector (q,1).
    return [((1,1,1),(0,0,1)),((1,q,0),(q/(q+1),1/(q+1),0))]


if __name__=="__main__":
    x,y = F(1,2),F(2,3)
    T = tensor(fractional(x*x),fractional(y*y))
    classes = dict(components(T))
    total = 0
    for (r,g),(s,h) in product(examples(x),examples(y)):
        c = [u*v for u in r for v in s]
        z = [u*v for u in g for v in h]
        C = classes[tuple(i for i,t in enumerate(c) if t)]
        for a in C:
            q = row(T,a)
            den = dot(q,z)
            assert den>=c[a]*z[a]/2>0
            for i,j in product(range(9),repeat=2):
                assert dot(q,mul(T,T[i][j],z))==c[i]*c[j]*den
                total += 1
    print("triple-product readings",total)
