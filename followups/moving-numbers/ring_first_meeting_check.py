"""Enumerate walks killed at the first coincidence, using integer counts."""
from itertools import combinations
from math import sin,pi,fsum
from ring_first_meeting import mode


def check(n,m):
    counts = {s:1 for s in combinations(range(n),m)}
    for k in range(19):
        for s,v in counts.items():
            if s[0]:
                continue
            gaps = (s[1],) if m == 2 else (s[1],s[2]-s[1],n-s[2])
            rhs = fsum(a*sin(h*pi*j/n)*(1-l/m)**k for j in gaps
                       for h in range(m-1,n,2) for a,l in [mode(n,h)])
            assert abs(v/m**k - rhs) < 1e-12
        counts = {s:sum(counts.get(tuple(sorted(s[:j]+((s[j]+1)%n,)+s[j+1:])),0)
                        for j in range(m)) for s in counts}


if __name__ == "__main__":
    for n in range(3,15):
        check(n,2)
        check(n,3)
    print("checked exact walk counts against both mode sums on rings 3 through 14")
