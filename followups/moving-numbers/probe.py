"""What can a site attached to the passive outputs receive?"""
from stream import CODE, ROWS, QUIET, drive, run
from bounded import edge_kick
from itertools import product


def attach(frames, shift=2):
    # Two new sites, one connected to each sign of output.
    edges = [(i,4+j) for j,group in enumerate(ROWS) for i in group]
    edges += [(13,15),(14,16)]
    x = [0]*15+[-shift,shift]
    p = x[:]
    for kicks in zip(*(drive(col) for col in zip(*frames))):
        y = [2*a-b for a,b in zip(x,p)]
        for i,d in enumerate(kicks):
            y[i] += d
        for i,j in edges:
            delta = edge_kick(x[j]-x[i],24,20)
            y[j] -= delta
            y[i] += delta
        p,x=x,y
        yield tuple(x)


def main():
    for lag in [0,1,2,8,31]:
        for s in product((0,1),(0,-1),(0,1),(0,-1)):
            if s==QUIET:
                continue
            frames=[QUIET]*lag+[s]+[QUIET]*3
            xs=list(attach(frames))
            assert all(x[15:]==(-2,2) for x in xs[:lag+2])
            assert xs[lag+2][15:]==(-2+int(max(s)>0),2-int(min(s)<0))
            assert xs[lag+1][4]==sum(s)
    print("first arrivals on both probes",5*15)
    z=CODE[0]+CODE[0]
    for shift in range(4):
        x=list(attach([QUIET]*3+[z]+[QUIET]*4,shift))
        print("offset",shift,"positive probe",[row[15] for row in x])
    for frames in [[z,z],[CODE[1]+CODE[1]],[CODE[-1]+CODE[1]],[z]]:
        sample=frames+[QUIET]*12
        outputs=list(attach(sample))
        baseline=list(run(sample))
        first=lambda k: next((i+1 for i,(a,b) in enumerate(zip(outputs,baseline)) if a[k]!=b[k]),None)
        print("symbols",frames,"first changes (sum, plus, minus)",first(4),first(13),first(14))
        print("positive contact", [q[13] for q in outputs[:9]],"probe",[q[15] for q in outputs[:9]])
    for size in range(1,4):
        for frames in product(product((0,1),(0,-1),(0,1),(0,-1)),repeat=size):
            sample=list(frames)+[QUIET]*8
            for i,(a,b) in enumerate(zip(attach(sample),run(sample)),1):
                if a[4]!=b[4]:
                    print("sum failure",frames,i,a[4],b[4])
                    assert (frames,i,a[4],b[4]) == (((0,0,0,-1),QUIET,(0,0,0,-1)),9,1,0)
                    return
    raise AssertionError("Expected the probe to disturb a later result")


if __name__ == "__main__":
    main()
