"""Dependent reuses of the same unknown packet, checked by endpoint interpolation."""
from weight_cost import SIX
from whole_word import packet


def chain(x):
    I,A,B,C=SIX[0]
    def mul(x,y):
        return packet(SIX,x,y)
    def plus(x,y):
        return tuple(a+b for a,b in zip(x,y))
    for _ in range(4):
        x=mul(plus(mul(A,x),C),plus(mul(x,B),mul(x,x)))
        yield x


if __name__=="__main__":
    for t in (1,2,7,11,25):
        rows=[list(chain((3,a,t-a,5))) for a in range(t+1)]
        for states in zip(*rows):
            x,y=states[0],states[-1]
            assert sum(x)==sum(y) and x[1]+x[2]==y[1]+y[2]
            for j,z in enumerate(states):
                assert all(t*r==(t-j)*p+j*q for p,q,r in zip(x,y,z))
    print("split sizes checked",5,"iterations",4)
