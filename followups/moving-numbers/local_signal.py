"""A reversible line circuit using one disjoint matching per tick."""
from fractions import Fraction as Q
from itertools import product


def layers(length):
    assert length>=1
    i,j=0,length
    travel=[]
    while j-i>1:
        active=[i]
        i+=1
        if j-i>1:
            active.append(j-1)
            j-=1
        travel.append(active)
    return travel,i


def apply(cells,mode,sign=1,back=True):
    seq,k=layers(len(cells)-1)
    states=list(cells)
    def swap(row):
        assert len({z for i in row for z in (i,i+1)})==2*len(row)
        for i in row:
            states[i],states[i+1]=states[i+1],states[i]
    for row in seq:
        swap(row)
    x,y=states[k]
    u,v=states[k+1]
    if mode=="a":
        x+=sign*v
        u+=sign*y
    elif mode=="b":
        x-=sign*u*u*Q(1,2)
        v+=sign*y*u
    elif mode=="out":
        x-=sign*u
        v+=sign*y
    else:
        raise ValueError(mode)
    states[k],states[k+1]=(x,y),(u,v)
    if back:
        for row in reversed(seq):
            swap(row)
    return states


def multiply(a,b,bus):
    d,e,w,o=(0,a),(0,b),(0,0),(0,0)
    start=d,e,w
    def call(x,y,mode,s):
        result=apply([x]+bus+[y],mode,s)
        assert result[1:-1]==bus
        return result[0],result[-1]
    d,w=call(d,w,"a",1)
    e,w=call(e,w,"b",1)
    w,o=call(w,o,"out",1)
    e,w=call(e,w,"b",-1)
    d,w=call(d,w,"a",-1)
    assert (d,e,w)==start
    return o


if __name__=="__main__":
    tests=0
    for length in range(1,28):
        depth=2*len(layers(length)[0])+1
        assert depth==length+(length%2==0)
        bus=[(Q(i+2,3),Q(4-i,5)) for i in range(length-1)]
        for a,b in product(range(-4,5),repeat=2):
            assert multiply(a,b,bus)==(0,a*b)
            tests+=1
    print("five local gates, complete relay recovery",tests)
    cells=[(1,2),(5,6),(7,8),(3,0)]
    y=apply(cells,"b",back=False)
    assert y[2][1]==6 and y[1:-1]!=cells[1:-1]
    print("incomplete return, middle answer",y[2][1],"far end",y[-1][1])
