"""Compare independent polynomial coefficient arithmetic on generated networks."""
from fractions import Fraction as Q
from random import Random
from twin_slope import run
from twin_views import view


def combine(a,b,mode):
    if mode=="*":
        out=[0]*(len(a)+len(b)-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):
                out[i+j]+=u*v
        return out
    n=max(len(a),len(b))
    return [x+(1 if mode=="+" else -1)*y
            for x,y in zip(a+[0]*(n-len(a)),b+[0]*(n-len(b)))]


if __name__=="__main__":
    rng=Random(187)
    for _ in range(80):
        inputs=[(rng.randint(-3,3),rng.randint(-2,2)) for _ in range(3)]
        program=[(rng.choice("+-*"),rng.randrange(j),rng.randrange(j)) for j in range(3,9)]
        polys=[list(w) for w in inputs]
        for mode,a,b in program:
            polys.append(combine(polys[a],polys[b],mode))
        z=polys[-1]
        assert view(run(inputs,program))==tuple(z[:2])
        t=Q(1,7)
        a,b=view(run(inputs,program,ell=t))
        assert a+t*b==sum(u*t**j for j,u in enumerate(z))
    print("independently expanded networks",80)
    for i in (2,6,12):
        inputs=[(1,1)]
        program=[("*",j,j) for j in range(i)]
        assert view(run(inputs,program))==(1,2**i)
    print("repeated squaring, ordinary one, slope",2**i)
