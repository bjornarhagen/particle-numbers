"""Check the two orbits in the literal finite motion generator."""
from ring_clock_laws import starts,steps


if __name__ == "__main__":
    for n in (3,6,9,12):
        states = list(starts(n,n//3,2*n//3))
        for kind in (0,1):
            for data in steps(n,kind,100):
                for heading in (-1,1):
                    vals = [data[h][a][b] for h,a,b in states if h == heading]
                    assert len(vals) == (2 if heading==1 else 6)
                    assert len(set(vals)) == 1
    print("two sign orbits on four rings for 100 proposal counts and both labels")
