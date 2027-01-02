"""One vessel. All effective subsets of the binary table, backwards coverability."""
from itertools import product, combinations_with_replacement as choose
from blind_comparison import I, A, B, C, BINARY, plus


def below(x,y):
    return all(a<=b for a,b in zip(x,y))


basis=I,A,B,C
rules=[(plus(x,y),BINARY[i][j]) for i,x in enumerate(basis)
       for j,y in enumerate(basis) if not below(BINARY[i][j],plus(x,y))]


def minima(target,allowed):
    work=[target]
    antichain=set(work)
    while work:
        goal=work.pop()
        if goal not in antichain:
            continue
        for consume,make in allowed:
            start=tuple(c+max(0,y-m) for c,y,m in zip(consume,goal,make))
            if not any(below(z,start) for z in antichain):
                antichain={z for z in antichain if not below(start,z)}
                antichain.add(start)
                work.append(start)
    return antichain


if __name__=="__main__":
    assert len(rules)==7
    for k in (1,2,3):
        caps=[0,0]
        for goal in choose(basis,k):
            y=tuple(map(sum,zip(*goal)))
            for mask in product(range(2),repeat=len(rules)):
                allowed=[r for r,b in zip(rules,mask) if b]
                for z in minima(y,allowed):
                    caps=[max(caps[0],max(z)),max(caps[1],sum(z))]
        print("target size, single and total maxima",k,*caps)
        assert caps[0]==2*k
