"""A sharper sufficient bound using a tilted binomial sub-count."""
from fractions import Fraction as F
from ring_direction_word import words
from ring_turn_windows import limits
from ring_affinity import multiplier, exp_bracket


def tilted(r,kappa,N,d):
    _,B,rho = limits(r,kappa)
    P,Q = list(words(r,0)),list(words(r,-1))
    lo,hi = multiplier(P,Q)
    group = range(2) if r==2 else (1,2,3)
    low = sum(P[i]*lo[i] for i in group)
    high = sum(P[i]*hi[i] for i in group)
    err = F(1,10**9)
    assert rho*low-err>d
    assert (P[-1]*lo[-1]-err/rho)/(high+err/rho)>F(18,100)
    assert (P[-1]*hi[-1]+err/rho)/(low-err/rho)<F(22,100)
    assert r==2 or P[1]*Q[2]==P[2]*Q[1]
    gap = F(8,100) if r==2 else F(43,10000)
    assert 1-hi[-1]/lo[-2]>gap
    minvar = 675 if r==2 else 215000
    assert F(9,10)*N*d*F(18,100)*F(82,100)>minvar
    assert F(41,100)**2<F(21,100)**2*minvar*gap**2
    assert N*d/200>24 and exp_bracket(24,80)[0]>10**10
    assert (1-B)*N>F(31,10)
    assert (F(21,100)+F(1,10**10))/exp_bracket(F(31,10))[0]<F(1,100)
    print(r,kappa,N,round(float((1-B)*N),6))


if __name__=="__main__":
    tilted(2,8,42000,F(127,1000))
    tilted(3,8,66500000,F(26,1000))
    tilted(2,198,22000,F(24,100))
    tilted(3,198,28200000,F(61,1000))
