"""Use fixed markers on each input to send two operations through one apparatus."""
from itertools import product
from handoff import machine,read


def mark(a,at):
    assert len(a)<=at
    return tuple(a)+(0,)*(at-len(a))+(1,)


def run(a,b,c,early=0):
    # Payload degree <=1, total count <=4. Markers at 4,4,8.
    d,k=8,5
    vals,stats=machine(mark(a,4),mark(b,4),mark(c,8),d,k,early=early)
    raw=read(vals,d,k)
    assert not any(raw[17:])
    return [raw[i:i+4] for i in range(0,17,4)],stats


def value(w,z):
    return sum(u*z**i for i,u in enumerate(w))


def check(a,b,c):
    rows,stats=run(a,b,c)
    for z in range(-3,4):
        x,y,u=[value(p,z) for p in (a,b,c)]
        assert [value(row,z) for row in rows]==[12*n for n in
            (x*y*u,u*(x+y),x*y+u,x+y,1)]
    return tuple(tuple(value(row,z)//12 for row in rows) for z in (-2,1)),stats


def main():
    answers=[]
    for a,b,c in product([(1,),(3,1)],repeat=3):
        result,stats=check(a,b,c)
        answers.append(result)
    assert len({x[0] for x in answers})==1
    print("one or 3+x, signed row and alternate rows",
          answers[0][0],len({x[1] for x in answers}))
    for i in range(3):
        tests=[]
        for z in [(),(2,1)]:
            w=[(1,),(0,1),(1,1)]
            w[i]=z
            result,stats=check(*w)
            tests.append(result)
        assert tests[0][0]==tests[1][0] and tests[0][1]!=tests[1][1]
        print("substituted empty or 2+x at input",i,tests)
    print("ticks, B, P, masses",stats)
    a,b,c=(1,),(0,1),(1,1)
    for e in (0,15,30):
        rows,_=run(a,b,c,early=e)
        result=tuple(value(row,-2) for row in rows)
        print("early ticks and raw signed bands",e,result)
        if e==30:
            assert result!=(24,12,-36,-12,12)


if __name__=="__main__":
    main()
