"""Two bounded programs. One measures disagreement, the other distinguishes two laws."""
from fractions import Fraction as Q
from near_readers import evaluate
from split_readers import retaining, basis


def witness(m,delta,doublings):
    t=Q(1,4)
    stages={1:(basis(m)[1],t,0)}
    def power(j):
        if j not in stages:
            a,x,h=power(j//2)
            b,y,k=power(j-j//2)
            stages[j]=(retaining(a,b,delta),x*y,1+max(h,k))
        return stages[j]
    p,x,h=power(m)
    assert all(max(map(abs,y))<=1 and abs(z)<=1 for y,z,_ in stages.values())
    for _ in range(doublings):
        p=tuple(v+v for v in p)
        x+=x
        assert max(map(abs,p))<=1 and x<=1
    return p[0],evaluate(p,t),x,h+doublings,len(stages)-1+doublings


if __name__=="__main__":
    for m in (3,6,12,20):
        a=witness(m,0,2*m)
        b=witness(m,0,2*m-2)
        c=witness(m,Q(1,4)**(m-1),2*m-2)
        assert a[:3]==(0,0,1) and b[:3]==(0,0,Q(1,4)) and c[:3]==(0,Q(1,4),Q(1,4))
        print("m, disagreement depth, two-law depth, distinct two-law gates",m,a[3],c[3],c[4])
