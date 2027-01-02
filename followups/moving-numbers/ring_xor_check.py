"""Check the static arithmetic on every light word through size twelve."""
from itertools import product
from blind_comparison import BINARY

checks=0
for size in range(1,13):
    for bits in product((0,1),repeat=size):
        work=list(bits)
        while len(work)>1:
            x=work.pop()
            y=work.pop(0)
            work.append(BINARY[x][y].index(1))
        assert work[0]==sum(bits)%2
        checks+=1
print("light words",checks)
