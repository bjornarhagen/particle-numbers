"""Check that absolute heavy type never enters the steering decision."""
from itertools import product
from fractions import Fraction as F
from blind_comparison import BINARY


for p in (F(0),F(1,4),F(1,2),F(1)):
    for x,y in product((0,1),(2,3)):
        rates={}
        for u,v in ((x,y),(y,x)):
            z=BINARY[u][v]
            assert sum(z)==1 and z[2]+z[3]==1
            rev=p*(1-z[y])
            for direction,r in ((1,1-rev),(-1,rev)):
                rates[direction]=rates.get(direction,0)+r/2
        assert rates[-1]==p*x/2 and rates[1]==1-p*x/2
    for x,y in product((2,3),repeat=2):
        z=BINARY[x][y]
        assert z[:2]==(1,1) and sum(z[2:])==1
    print("relative steering and heavy birth checked",p)
