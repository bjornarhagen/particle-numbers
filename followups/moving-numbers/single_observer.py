"""One reference elected internally. Two pivot locations swap after each comparison."""
from itertools import product
from blind_comparison import I, A, BINARY, mul
from one_view import weight


def swap(x):
    i,a,b,c=x
    return i,a,c,b


def recover(w):
    a,v,s,d=w
    return v-2*(s+d),a,s,d


def outputs(x):
    i,a,b,c=x
    y=mul(x,A)
    if b+c==0:
        yield (a,i,0,0)
        return
    for j in (2,3):
        if not y[j]:
            continue
        reserve=list(y)
        reserve[0]=0
        reserve[j]-=1
        elected=BINARY[0][j]
        todo=[(b,c,elected.index(1),0,0,0)]
        seen=set()
        while todo:
            state=todo.pop()
            if state in seen:
                continue
            seen.add(state)
            u,v,p,place,left,right=state
            assert (p==j)==(place==0)
            assert left+right+u+v==b+c
            if u+v==0:
                yield (a,weight(reserve)+weight(BINARY[0][p]),left,right)
            for k,n in ((2,u),(3,v)):
                if n:
                    drop,l,r,s=BINARY[p][k]
                    assert drop==l==r+s==1
                    other=(k!=p)^bool(place)
                    todo.append((u-(k==2),v-(k==3),2+s,1-place,
                                 left+(not other),right+other))


if __name__=="__main__":
    packets=outcomes=0
    for x in product(range(9),repeat=4):
        if sum(x)>8:
            continue
        readings=set(outputs(x))
        answers={recover(w) for w in readings}
        assert answers and answers<={x,swap(x)}
        packets+=1
        outcomes+=len(readings)
    print("packets, distinct readings per packet summed",packets,outcomes)
    for x in ((1,2,3,4),(0,0,2,0),(0,0,1,1)):
        print(x,sorted(set(outputs(x))))
