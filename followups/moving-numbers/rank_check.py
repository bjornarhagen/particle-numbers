"""A five-row determinant by explicit permutations, and a four-point witness."""
from itertools import permutations
from fractions import Fraction as Q
from sensor_rank import coefficients


def det(rows):
    from math import prod
    n = len(rows)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               *prod(rows[k][p[k]] for k in range(n)) for p in permutations(range(n)))


o,t,z = (1,0,0),(0,1,0),(0,0,1)
rows = [coefficients(x,y) for x,y in [(z,o),(t,t),(t,o),((0,1,1),o),(o,o)]]
print("coefficient determinant",det(rows))
assert det(rows)
p = [Q(3*(2*i+1),56) for i in range(4)]
v = [[1,x,x*x,x**3] for x in p]
assert det(v)==12*Q(3,28)**6
print("four-point determinant",det(v))
