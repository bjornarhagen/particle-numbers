"""Build the full event trace languages of two tiny inputs."""
from functools import lru_cache
from observation_stop import successors, projection, twin


@lru_cache(None)
def traces(x):
    children=list(successors(x))
    if not children:
        return {(projection(x),)}
    return {(projection(x),)+t for y in children for t in traces(y)}


if __name__=="__main__":
    for s in [(0,1,2,0),(1,1,2,1),(1,1,3,1),(0,2,3,0)]:
        a=traces(s)
        b=traces(twin(s))
        k=len(next(iter(a)))
        assert a<={t[:k] for t in b}
        assert all(len(t)>k for t in b)
        print("seed, unequal traces, equal traces",s,len(a),len(b))
