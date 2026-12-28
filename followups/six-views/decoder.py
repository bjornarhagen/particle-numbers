"""Read six answers using only (time mod 1, position mod 1, copied sign).
Time and position measured in exact eighths. Run offline with Python -B.
"""
from collections import Counter
from itertools import product
from sweep import PORTS, install, walk, check

def capture(A,B,layout=(0,0),shift=0):
    cells = [[] for _ in range(128)]
    for r in install(B,layout[1]):
        cells[r.start].append(r)
    for l in install(A,layout[0]):
        p0 = (l.start + (shift if l.item >= 0 else 0)) % 128
        for p,t in walk(p0, l.direction):
            for r in cells[p]:
                if l.z+r.z > 5:
                    yield t%8, p%8, r.direction if l.direction > 0 else -r.direction

def read(hist):
    # Count over histogram keys. No query identifiers, absolute times, integer
    # positions or original directions enter this function.
    def scan(x,y):
        return sum(s*count for (t,p,s),count in hist.items()
                   if min(p,8-p) == y and t == (s*y-x)%8)
    total = scan(2,2)
    diff = scan(2,3)
    return ((total+diff)//2, (total-diff)//2, total, diff, scan(3,2), scan(1,1))

def truth(A,B):
    a,b = sum(A),sum(B)
    return (a,b,a+b,a-b,b-a,a*b)

def time_sign(A,B):
    return Counter((t,s) for t,p,s in capture(A,B))

def main():
    cases = events = 0
    for A,B,L in product(PORTS, PORTS, ((0,0),(2,5))):
        hist = Counter(capture(A,B,L))
        actual = read(hist)
        check(actual == truth(A,B), (A,B,L,actual))
        events += sum(hist.values())
        cases += 1
    print("Exact decoded panels =",cases,"scalar readings =",6*cases,"stamps =",events)
    a,b = (-1,),(1,1)
    h1,h2 = time_sign(a,b),time_sign(b,a)
    check(h1 == h2 and truth(a,b) != truth(b,a), "time-only control")
    print("A=(-1,), B=(1,1) versus swapped. All centers zero.")
    print("Identical (time mod 8 eighths, sign) histogram:",sorted(h1.items()))
    print("Different target readings",truth(a,b),truth(b,a))
    A = B = (1,)
    actual = read(Counter(capture(A,B,shift=1)))
    check(actual != truth(A,B), "off-grid control")
    print("A=B=(1,), left data centers shifted +1/8. Ideal tagged answers",
          truth(A,B),"decoded",actual)
    print("PASS")

if __name__ == "__main__":
    main()
