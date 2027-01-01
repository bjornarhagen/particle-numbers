"""Direct test of the amplitude ratios of bare waves at two read positions."""
from fractions import Fraction as Q
from triples import launch, matrix, dot, nodes
from moments import at, response

t = (0,1,0)
one = (1,0,0)
g,h = launch(t,1,-1),launch(t,1,1)
u,v = response(g,h)
assert u==0
p = [dot(v,row) for row in matrix]
assert all(x>0 for x in p[:-1]) and p[-1]==0
wrong = launch((0,0,1),1,1)
carrier = launch(one,1,1)
assert at(wrong,nodes[2])>0 and at(wrong,nodes[1])<0
assert all(at(carrier,s)>0 for s in nodes[:-1])
assert min(p[2],p[1]) > Q(43,10**7)/32**2
print("two positive output coefficients",p[2],p[1])
print("required opposite launch signs",at(wrong,nodes[2]),at(wrong,nodes[1]))
