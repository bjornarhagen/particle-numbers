"""Independent headings and delayed coalescence. Finite conservative constants."""
from fractions import Fraction as F
from ring_merge import unmerged
from ring_unit import expo
from ring_affinity import exp_bracket

N=10**14
D=100000
B=30000000
S=400000000
W=100000000
T=N//4+W
K=10**6


def proof():
    # Free Poisson paths, both signs. The positive cumulant dominates.
    r=F(12,10**7)
    z=T*(expo(r)-1-r)-B*r
    assert z<-17
    clocks=8/exp_bracket(F(17),80)[0]
    # Gap reaches zero or wraps around, before the required delay.
    u=F(1,8000)
    early_exp=S*(expo(u)+expo(-u)-2)-D*u
    wrap_exp=early_exp-(N-2*D)*u
    assert early_exp<-F(624,100) and wrap_exp<-17
    early=1/exp_bracket(F(624,100))[0]+1/exp_bracket(F(17),80)[0]
    late=unmerged(N//8,D)
    race=F(5,K)+F(4,K*K)
    # Error bound for either initial label.
    error=clocks+(early+late)/2+race
    assert error<F(1,100)
    # Endpoint margins for relative positions in the proof.
    assert D+3*B+2 < 2*W and 2*W+D+3*B < 2*S
    assert 2*D+3*B+2 < 2*W
    assert N//8 > 10*(D+3*B+W)
    return clocks,early,late,race,error


if __name__=="__main__":
    print("clock, early, late, contact and total errors",*map(float,proof()))
    # Hoeffding with margin at least .0525.
    assert 2*840*F(525,10000)**2>F(4606,1000)
    assert exp_bracket(F(4606,1000))[0]>100
    print("840 launches, I if proportion above 5/16")
