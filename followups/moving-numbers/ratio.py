"""Reversible rotation programs. The projection is the first coordinate divided by the second."""
from math import sqrt
from itertools import product


def program(commands,bound):
    """Each step uses fresh axes. Commands never access a transported value."""
    k=1/(4*bound)
    c,s=3/5,4/5
    gates=[]
    for t,(op,b) in enumerate(commands):
        assert abs(b)<=bound
        j=2+t*4
        if op=="*":
            gates.append([(0,j,k*b),(1,j+1,k)])
        else:
            assert op=="+"
            gates.append([(1,j,c),(0,j+1,k/c),(1,j+2,k/c),
                          (j,j+3,k*b/(s*s)),(j,0,c)])
    return gates


def apply(x,step,reverse=False):
    for i,j,c in (reversed(step) if reverse else step):
        s=sqrt(1-c*c)*(-1 if reverse else 1)
        x[i],x[j]=c*x[i]-s*x[j],s*x[i]+c*x[j]


def run(start,commands,bound):
    steps=program(commands,bound)
    initial=[float(start),1.0]+[0.0]*(4*len(steps))
    x=initial.copy()
    value=start
    for t,(step,(op,b)) in enumerate(zip(steps,commands),1):
        apply(x,step)
        value=value*b if op=="*" else value+b
        assert abs(x[0]/x[1]-value)<1e-8*(1+abs(value))
        assert abs(x[1]*(4*bound)**t-1)<1e-12
        assert abs(sum(v*v for v in x)-1-start*start)<1e-9
    out=x.copy()
    for step in reversed(steps):
        apply(x,step,True)
    assert max(abs(u-v) for u,v in zip(initial,x))<1e-10
    return out


def main():
    symbols=list(product("+*",(-2,0,1)))
    n=0
    for commands in product(symbols,repeat=4):
        for start in (-1,0,2):
            run(start,commands,2)
            n+=1
    print("all prefixes, norm and reversal",n)
    for spelling in [(1,0),(3,1)]:
        # The first command represents either 1 or 3+x.
        a,b=(spelling[0]+z*spelling[1] for z in (-2,1))
        x=run(2,[("*",a),("+",-2),("*",3)],4)
        y=run(2,[("*",b),("+",1),("*",3)],4)
        print("first spelling, readings",("one" if b==1 else "three plus x"),
              round(x[0]/x[1]),round(y[0]/y[1]))
    z=run(-3,[("*",0),("+",2),("*",-2)],3)
    p=run(1,[("*",0),("+",2),("*",-2)],3)
    assert abs(z[0]/z[1]-p[0]/p[1])<1e-10
    print("hidden difference after zero and two further operations",round(z[2]-p[2],5))


if __name__=="__main__":
    main()
