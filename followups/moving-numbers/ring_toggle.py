"""The unique discrepant light propagates or vanishes, never branches."""
from fractions import Fraction as F
from itertools import product
from blind_comparison import BINARY

for v in range(4):
    left=(BINARY[0][v],BINARY[1][v])
    right=(BINARY[v][0],BINARY[v][1])
    if v<2:
        for pair in (left,right):
            assert set(pair)=={(1,0,0,0),(0,1,0,0)}
    else:
        assert right[0]==right[1] and left[0]!=left[1]
for n in range(1,9):
    trials=list(product((0,1),repeat=n))
    for original in (0,1):
        wrong=0
        for toggle in (0,1):
            for order in trials:
                fires=[(original^toggle)*x for x in order]
                wrong+=(int(any(fires))^toggle)!=original
        assert F(wrong,2*len(trials))==F(1,2**(n+1))
print("table coupling and ideal detector checked through eight copies")
