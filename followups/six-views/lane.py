"""One periodic launch. Exact rational material queries in a separate step."""
from fractions import Fraction as F
from math import lcm
from typing import NamedTuple

L = 16


class Branch(NamedTuple):
    center: int       # numerator at the movie's scale
    tilt: int
    side: int
    direction: int
    positive: int     # face reached on a positive pass
    negative: int     # face reached on a negative pass


class Film(NamedTuple):
    scale: int
    frames: tuple     # starting center of every whole left interval
    right: tuple      # stationary whole intervals
    moves: tuple      # unit strokes resolving the period
    narrow: bool


class Hit(NamedTuple):
    time: F
    location: F
    mark: int


def freeze(left,right,*,guides=(True,True),narrow=False,moves=(1,)*L):
    """No probe argument. Keep every material point on each stored branch.
    A nonstandard schedule is a control with equal-duration unit strokes.
    """
    left,right,moves = tuple(left),tuple(right),tuple(moves)
    assert all(v in (-1,1) for v in moves) and sum(moves)%L==0 and moves
    assert len(guides)==2
    d = lcm(*(c.denominator for c,s in left+right))
    def launch(port,guide,upper):
        spans = []
        source = [(c,s,1) for c,s in port]
        if guide:
            source.append((0,1,0))
        for c,s,i in source:
            assert s in (-1,1)
            for side in ((1,) if upper else (-1,1)):
                v = s if side==-1 else -s
                spans.append(Branch(int(c*d)%(L*d),i,side,v,v,-v))
        return tuple(spans)
    moving = launch(left,guides[0],narrow)
    fixed = launch(right,guides[1],False)
    frames = []
    for stroke in moves:
        frames.append(moving)
        moving = tuple(p._replace(center=(p.center+p.direction*stroke*d)%(L*d))
                       for p in moving)
    assert frames[0]==moving
    return Film(d,tuple(frames),fixed,moves,narrow)


def contacts(film,point,*,face="arrival",stats=None):
    """Stream exact events. Order within each stroke is immaterial.
    face other than arrival is a deliberately broken control.
    """
    x,y = map(F,point)
    assert abs(x)<4 and abs(y)<4
    d = lcm(film.scale,8*x.denominator,8*y.denominator)
    ring = L*d
    X,Y = int(x*d/8),int(y*d/8)
    factor = d//film.scale
    cells = [[] for _ in range(L)]
    for r in film.right:
        pos = (r.center*factor+r.direction*Y)%ring
        height = 16*r.tilt*Y+d*r.side
        cells[pos//d].append((pos,height,r.positive,r.negative))
    tests = meetings = touches = 0
    for k,(row,move) in enumerate(zip(film.frames,film.moves)):
        for p in row:
            pos = (p.center*factor+p.direction*X)%ring
            height = 16*p.tilt*X+d*p.side
            travel = p.direction*move
            for slot in (pos//d,(pos//d+travel)%L):
                for target,z,front,back in cells[slot]:
                    tests += 1
                    gap = ((target-pos) if travel>0 else (pos-target))%ring
                    if gap>=d:
                        continue
                    if gap==0 and film.moves[k-1]!=move:
                        touches += 1
                        continue
                    meetings += 1
                    if height+z<=5*d or (film.narrow and height+z>7*d):
                        continue
                    if face=="arrival":
                        sign = front if travel>0 else back
                    elif face=="launch":
                        sign = front if p.direction>0 else back
                    elif face=="front":
                        sign = front
                    elif face=="travel":
                        sign = travel
                    else:
                        raise ValueError(face)
                    yield Hit(F((k*d+gap)*L,len(film.moves)*d),F(target,d),sign)
    if stats is not None:
        stats.update(tests=tests,meetings=meetings,touches=touches)


def output(film,point,**kw):
    """One reusable unit mark per admitted crossing, without cancellation."""
    return tuple((int(h.location),h.mark) for h in contacts(film,point,**kw))
