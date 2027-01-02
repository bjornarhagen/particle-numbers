"""Expected time until the last vote with exchangeable mobile references and local activation."""
from fractions import Fraction as F
from functools import lru_cache


def duration(h,mu):
    @lru_cache(None)
    def mean(pending,waiting,own):
        if not pending and not own:
            return F(0)
        active=h-pending-waiting
        rate=F(active,h)
        total=value=F(0)
        if pending:
            total+=rate*pending
            value+=rate*pending*mean(pending-1,waiting+1,own)
        if waiting:
            total+=mu*waiting
            value+=mu*waiting*mean(pending,waiting-1,own)
        if own:
            total+=rate
            value+=rate*mean(pending,waiting,0)
        return (1+value)/total
    return mean(h-1,0,1)


if __name__=="__main__":
    for h in (1,2,4,8,16,32,64):
        j=sum(F(1,k) for k in range(1,h+1))
        t=duration(h,1)
        assert t<=7*j and t<=h*j
        print("heavy, serial, mobile, upper",h,round(float(h*j),4),round(float(t),4),round(float(7*j),4))
