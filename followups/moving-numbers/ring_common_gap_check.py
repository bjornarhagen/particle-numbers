"""Two possible failures of a coincidence between arithmetic and observation."""
from fractions import Fraction as F
from ring_positive_five import perturb
from ring_common_gap import extend
from ring_table_equivalence import compare
from ring_eight_readings import basis


if __name__=="__main__":
    a,b = extend(0),extend(1)
    assert compare(a,b)[0]
    for t in (a,b):
        for j in range(8):
            assert all(t[1][j][i]==t[2][j][i] for i in (0,3,4,5,6,7))
    t,u = [perturb(s,F(1,10)) for s in (0,1)]
    changes = [[x-y for x,y in zip(a,b)] for p,q in zip(t,u) for a,b in zip(p,q)]
    assert len(basis(changes))==1
    assert any(row[1]!=0 for row in changes)
    assert not compare(t,u)[0]
    print("common quotient loses less on indistinguishable tables, more on the perturbed pair")
