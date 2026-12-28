"""Independent exact microsteps, masked queries, reversals and limits."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random
import lane


def signed(arrivals):
    weights = Counter()
    for t,p,s in arrivals:
        weights[p] += s
    return {p:s for p,s in weights.items() if s}


def read(seq):
    return sum(r[-1] for r in seq)


def literal(a,b,X,Y,guides):
    # Integers in 64ths of a site, coordinates in eighths.
    # No event times computed. Move one unit on every microtick.
    moving = []
    fixed = defaultdict(list)
    for which,port,Q,add in [(0,a,X,guides[0]),(1,b,Y,guides[1])]:
        shapes = [(int(64*c),s,Q) for c,s in port]
        if add:
            shapes.append((0,1,0))
        for c,s,q in shapes:
            branches = ((c+s*Q,s,2*q-8),(c-s*Q,-s,2*q+8))
            for pos,order,h in branches:
                if which:
                    fixed[pos%1024].append((order,h))
                else:
                    moving.append([pos%1024,order,h])
    seen = Counter()
    for t in range(1024):
        for row in moving:
            pos,step,z = row
            for face,w in fixed.get(pos,()):
                if z+w>40:
                    seen[t,pos,face*step] += 1
            row[0] = (pos+step)%1024
    return seen


def freeze_queries(seed):
    rng = Random(seed)
    def port():
        return tuple((F(rng.randrange(1024),64),rng.choice((-1,1)))
                     for k in range(rng.randrange(7)))
    films = []
    for i in range(96):
        a,b = port(),port()
        guides = ((True,True),(True,False),(False,True),(False,False))[i%4]
        films.append(((a,b,guides),tuple(lane.freeze(a,b,guides=guides,narrow=k)
                                         for k in (False,True))))
    pool = [(x,y) for x,y in product(range(-31,32),repeat=2) if x%8 or y%8]
    # Choose every query after all preparations. Deliberately include ties.
    rng.shuffle(films)
    return [(truth,movies,rng.sample(pool,12)) for truth,movies in films]


def submit(movies,queries):
    return tuple(tuple(tuple(lane.contacts(f,(F(x,8),F(y,8)))) for f in movies)
                 for x,y in queries)


def masked():
    source = sha256(Path(lane.__file__).read_bytes()).hexdigest()
    assert source=="923bd6e3b9898ad62006c34ffa101c67f4abc1d7214c06ba7746c0aba846f076"
    jobs = freeze_queries(int(source[-16:],16))
    replies = [submit(movies,queries) for _,movies,queries in jobs]
    print("forward SHA256",source)
    print("replies before scoring SHA256",sha256(repr(replies).encode()).hexdigest())
    full = short = queries = boundary = nonzero = distinct_time = 0
    points = set()
    for ((a,b,guides),movies,positions),row in zip(jobs,replies):
        for (X,Y),(w,v) in zip(positions,row):
            target = literal(a,b,X,Y,guides)
            assert Counter((64*t,64*p,s) for t,p,s in w)==target
            assert signed(w)==signed(v)
            def coef(q):
                return int(12<q<=20)-int(20<q<=28)
            assert read(w)==(guides[1]*coef(X)*read(a)+guides[0]*coef(Y)*read(b)
                              +coef(X+Y)*read(a)*read(b))
            full += len(w)
            short += len(v)
            nonzero += read(w)!=0
            boundary += bool({12,20,28}.intersection({X,Y,X+Y}))
            distinct_time += sorted(w)!=sorted(v)
            queries += 1
            points.add((X,Y))
    print("masked",len(jobs),"pairs",queries,"queries",len(points),"distinct",
          nonzero,"nonzero",boundary,"on boundary lines")
    print("exact time, place and sign hits",full,"narrow hits",short,
          "different raw streams",distinct_time)


ONE = ((0,1),)
NEG = ((0,-1),)
MUL = (1,1)
SUM = (2,2)


def boundaries():
    eps = F(1,10**15)
    for dx in (-eps,0,eps):
        f = lane.freeze(((dx,1),),ONE)
        records = tuple(lane.contacts(f,MUL))
        assert len(records)==1 and records[0].time==dx%16
        print("left center",str(dx),"single hit at",str(records[0].time))
    for r in (F(3,2),F(5,2),F(7,2)):
        values = []
        for x in (r-eps,r,r+eps):
            f = lane.freeze(ONE,())
            g = lane.freeze(ONE,(),narrow=True)
            w = tuple(lane.contacts(f,(x,0)))
            assert signed(w)==signed(lane.contacts(g,(x,0)))
            values.append(read(w))
        assert values=={F(3,2):[0,0,1],F(5,2):[1,1,-1],F(7,2):[-1,-1,0]}[r]
        print("left limit, strict value, right limit at",str(r),values)
    f = lane.freeze(ONE*9,ONE*7)
    hits = tuple(lane.contacts(f,MUL))
    assert len(set(hits))==1 and read(hits)==63 and hits[0].time==0
    print("simultaneous copies",len(hits),"distinct events ignoring multiplicity",len(set(hits)))
    early = []
    for narrow in (False,True):
        out = list(lane.contacts(lane.freeze(ONE,NEG,narrow=narrow),SUM))
        early.append((read(h for h in out if h.time<1),read(out)))
    print("at time 1 and after full period, full vs narrow",early)
    assert early[0]!=early[1] and early[0][-1]==early[1][-1]==0


def reversals():
    # At a turn with no passage we emit nothing. Strokes split [0,16).
    moves = (1,-1)+(1,)*16
    for narrow in (False,True):
        g = lane.freeze(((F(1,2),1),),ONE,moves=moves,narrow=narrow)
        hits = tuple(lane.contacts(g,MUL))
        wrong = read(lane.contacts(g,MUL,face="launch"))
        assert [h.mark for h in hits]==[1,-1,1] and wrong==3
        print("reversal narrow",narrow,[(str(h.time),h.mark) for h in hits],
              "frozen face error",wrong)
    ports = [(),ONE,NEG,ONE+NEG,((F(1,2),-1),(4,1),(4,1))]
    views = [(x,y) for x,y in product(range(-3,4),repeat=2)]
    count = changed = touch = 0
    for a,b in product(ports,repeat=2):
        base = lane.freeze(a,b)
        for schedule in (moves,(-1,)*3+(1,)*19,(1,-1)*4+(1,)*16):
            full = lane.freeze(a,b,moves=schedule)
            reduced = lane.freeze(a,b,moves=schedule,narrow=True)
            for p in views:
                stats = {}
                w = list(lane.contacts(full,p,stats=stats))
                v = list(lane.contacts(reduced,p))
                regular = list(lane.contacts(base,p))
                assert signed(w)==signed(v)==signed(regular)
                touch += stats["touches"]>0
                changed += len(w)!=len(regular)
                count += 1
    print("backtracking signed measures",count,"changed raw count",changed,
          "cases with touches before filtering",touch)
    for moves in ((1,-1),(-1,)*16,(1,)*32):
        f = lane.freeze(ONE,ONE,moves=moves)
        actual = read(lane.contacts(f,MUL))
        assert actual==sum(moves)//16
        print("net laps",sum(moves)//16,"product reading",actual)


def obstruction():
    # Enumerate every height-only mask on the 10 reachable combined heights.
    points = [(2,-2),(-2,2),(2,2),(2,3),(3,2),(1,1)]
    levels = set()
    equations = []
    for A,B in product((0,1),repeat=2):
        for (x,y),answer in zip(points,[A,B,A+B,A-B,B-A,A*B]):
            contributions = Counter()
            for i,j in product(range(A+1),range(B+1)):
                for e,f in product((-1,1),repeat=2):
                    z = 2*i*x+e+2*j*y+f
                    contributions[z] += e*f
                    levels.add(z)
            equations.append((contributions,answer))
    fits = []
    for choices in product((0,1),repeat=len(levels)):
        gate = dict(zip(sorted(levels),choices))
        if all(sum(gate[z]*value for z,value in weights.items())==expected
               for weights,expected in equations):
            fits.append([z for z,yes in gate.items() if yes])
    print("heights",sorted(levels),"binary masks",2**len(levels),"passing",fits)
    assert fits==[[6,8,10,12]] and len(levels)==10


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    masked()
    boundaries()
    reversals()
    obstruction()
