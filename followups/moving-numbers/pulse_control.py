"""Direct pulse propagation in both groupings and a variance example."""
from itertools import product
from reused_phase import gate


if __name__=="__main__":
    a,b=(2,0,2,0),(2,2,0,0)
    inputs=[tuple(int(i==k) for k in range(4)) for i in range(4)]
    for x,y,z in product(inputs,repeat=3):
        for p,q in ((a,b),(b,a)):
            left=[sum(gate(gate(x,y,p,r),z,q,r)) for r in range(4)]
            right=[sum(gate(x,gate(y,z,p,r),q,r)) for r in range(4)]
            assert sorted(left)==sorted(right)==[0,0,0,4]
    print("64 triples, two groupings and two schedules. Output distribution",sorted(left))
