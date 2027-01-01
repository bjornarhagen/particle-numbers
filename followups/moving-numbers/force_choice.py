"""Discrete second differences of what a two-by-two interaction can see."""
from itertools import product


def mixed(g,x,y):
    def d(h):
        return g(h+1)-g(h-1)-g(1)+g(-1)
    return d(y[1]-x[0])+d(y[0]-x[1])-d(y[0]-x[0])-d(y[1]-x[1])


def examples():
    table=[
        ("cubic",lambda n:n**3+4*n),
        ("change slope",lambda n:n**3+99*n),
        ("quadratic and parity",lambda n:n**3+2*n*n+20*n+1-2*(n%2)),
        ("linear",lambda n:n),
        ("fifth",lambda n:n**5+4*n),
        ("clip at four",lambda n:max(-4,min(4,n))**3+4*n),
    ]
    for title,g in table:
        count=0
        bad=None
        for t in product(range(-3,4),repeat=4):
            x=t[:2]
            y=t[2:]
            value=mixed(g,x,y)
            expected=12*(x[0]-x[1])*(y[0]-y[1])
            if value!=expected:
                count+=1
                if bad is None:
                    bad=t,value,expected
        print(title,count,"mismatches out of",7**4,"first",bad)
        assert (count==0)==(title in ["cubic","change slope","quadratic and parity"])


def reconstruct(one,gain,n):
    g=[0,one]
    for r in range(1,n):
        g.append(g[r-1]+2*one+gain*r*r//2)
    return g


examples()
for one in range(-5,8):
    for c in range(-4,5):
        assert reconstruct(one,12*c,50)==[c*x**3+(one-c)*x for x in range(51)]
print("odd-law recurrences for 117 combinations through distance 50")
