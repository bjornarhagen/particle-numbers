"""Whole coefficient lists through a second set of the same oriented links."""
from itertools import product
from records import build,evolve,multiply
from probes import nearest


def value(p,z):
    return sum(a*z**i for i,a in enumerate(p))


def gain(scales):
    result=2
    for u in scales[:-1]:
        result*=24*(u//scales[0])
    return result


def trial(pairs,k,reserve=0,base=None):
    data=build(pairs,1,k,base,reserve=reserve)
    scales=data["scales"]
    G=scales[-1]
    record=[]
    def probe(t,x,v):
        level=t-data["t0"]
        if level<0 or level>=len(pairs):
            return
        rows=data["history"][level]
        positions={i:nearest(x[i],G//scales[level]) for row in rows for i in row}
        current=[sum(a*positions[i] for i,a in row.items()) for row in rows]
        record.append(current)
    out=evolve(data,hook=probe)
    expected=[1]
    for level,(a,b) in enumerate(pairs):
        expected=multiply(expected,multiply(a,b))
        raw=expected if base is None else [value(expected,base)]
        assert record[level]==[x*gain(scales[:level+1]) for x in raw]
    assert out==record[-1]
    return (tuple(value(out,z)//gain(scales) for z in (-2,1)),
            (data["T"],len(data["x"]),G.bit_length()),record)


def main():
    choices=[(1,0),(3,1)]
    seen=set()
    for a,c,e in product(choices,repeat=3):
        p=[(a,(1,1)),(c,(0,1)),(e,(1,0))]
        ans,stats,rec=trial(p,4)
        assert ans[0]==2
        seen.add(ans)
    print("eight representative choices, final readings",sorted(seen))
    print("ticks, masses, grid denominator bits",stats)
    for zero in [(0,0),(2,1)]:
        p=[((1,1),(1,0)),(zero,(0,1)),((0,1),(1,1))]
        ans,stats,rec=trial(p,3)
        assert ans[0]==0
        print("middle packet and final readings",zero,ans)
    pairs=[((1,1),(1,0)),((0,1),(2,0)),((1,1),(1,0))]
    ans,stats,_=trial(pairs,3,reserve=3)
    assert ans==(-4,8)
    print("three additional wait ticks",ans,stats)
    for z in (-2,1):
        result,stats,_=trial(pairs,3,base=z)
        print("evaluation encoded in links",z,result[0],stats)
    p=pairs+[((0,1),(0,1))]
    ans,stats,_=trial(p,3,base=-2)
    assert ans[0]==-16
    print("eight input factors at -2",ans[0],stats)


if __name__=="__main__":
    main()
