"""Compile ordered binary gates into fixed tracks, including x*x and fan-out."""
from fractions import Fraction as Q
from itertools import product
from packet_chain import events, evolve
from packet_shear import first, express


def compile_tracks(inputs,program):
    graph=[(1,[]) for _ in range(inputs)]
    lookup=list(range(inputs))
    for op,a,b in program:
        assert 0<=a<len(lookup) and 0<=b<len(lookup)
        i=len(graph)
        for j in (a,b):
            graph.append((-1,[(lookup[j],"vertical",1)]))
        modes=("*"==op)
        assert op in ("*","+","-")
        actions=[(i,"horizontal" if modes else "vertical",1),
                 (i+1,"shear" if modes else "vertical",-1 if op=="-" else 1)]
        lookup.append(i+2)
        graph.append((1,actions))
    return graph,lookup


def test(program):
    graph,lookup=compile_tracks(2,program)
    order=events(graph)
    for x,y in product(range(-2,3),repeat=2):
        vals=[x,y]
        for op,a,b in program:
            u,v=vals[a],vals[b]
            vals.append({"+":u+v,"-":u-v,"*":u*v}[op])
        seeds=[express(x,-1),express(y,2)]
        result=evolve(seeds,graph,order)
        assert [first(result[i]) for i in lookup]==vals
    return len(order),order[-1][0]+Q(1,2)


if __name__=="__main__":
    import random
    rng=random.Random(180184)
    for trial in range(32):
        program=[(rng.choice("+-*"),rng.randrange(k),rng.randrange(k))
                 for k in range(2,9)]
        edges,finish=test(program)
        assert edges==28 and finish==Q(181,2)
    print("programs 32, assignments 800, tracks 23, encounters",edges,"finish",finish)
    print("six repeated squares",test([("*",i,i) for i in [0,2,3,4,5,6]]))
