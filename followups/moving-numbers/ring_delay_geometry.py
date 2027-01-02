"""Enumerate heading cases using rational bounds on the collision coordinates."""
from fractions import Fraction as F
from itertools import product
from ring_delay_gap import N,D,B,S,T,proof

signs=(-1,1)
assert N%8==0
scores=[0,0]
for u,v,w,coin in product(signs,repeat=4):
    for label in (0,1):
        if u==v:
            # Before the first merge both original paths are within D+B of u*t.
            # After merger, relative path at t is u*tau + z*(t-tau) - w*t.
            z=coin if label else u
            low,high=S,N//8
        elif u==1:
            # First collision is inside [0,D].
            z=coin
            low,high=0,(D+2*B)//2
        else:
            # An opposite-sign gap cannot close before this time.
            low=N//4-D-B
            assert 2*T+2*B<N-D
            # First two lights are still nearly opposite at the possible contact.
            assert 2*low+D-2*B>2*(T-low)+3*B
            assert N-2*T-D-2*B>2*(T-low)+3*B
            continue
        assert high<N//4-D-2*B
        def position(t,delay):
            return (u*delay if u==v else 0)+z*(t-delay)-w*t
        final=[position(T-2,d) for d in (low,high)]
        margin=D+3*B
        if min(final)>N//2+margin or max(final)<-N//2-margin:
            scores[label]+=1
        else:
            # Absolute maximum on this trapezoid occurs at a corner.
            assert max(abs(position(t,d)) for d in (low,high)
                       for t in (d,T))<N//2-margin
assert scores==[6,4]
print("weight one, I and A ideal cases / 16",*scores)
assert proof()[-1]<F(1,100)
