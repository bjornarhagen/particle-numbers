"""Sum over actual intermediate labels, without the word recursion."""
from fractions import Fraction as F
from itertools import product
from ring_late_moments import graded
from ring_direction_word import words


def direct(r,s,p):
    T = graded(r,abs(s))
    Y = T[2][2 if s>=0 else 3]
    def walk(k,i):
        if not k:
            return [F(1)]
        outcomes = [F(0)]*(2**k)
        for j,mass in enumerate(T[i][1]):
            if not mass:
                continue
            for b,z in enumerate((1,-1)):
                weight = mass*(1+z*p*(i==j))/2
                for t,value in enumerate(walk(k-1,j)):
                    outcomes[t+b*2**(k-1)] += weight*value
        return outcomes
    return [sum(col) for col in zip(*([mass*x for x in walk(r-1,i)]
                                     for i,mass in enumerate(Y) if mass))]


if __name__=="__main__":
    for r in range(2,5):
        for s in (-1,0,1):
            full = list(words(r,s))
            for p in (F(1),F(1,3),F(0)):
                obs = direct(r,s,p)
                assert obs==list(words(r,s,p))
                flip = (1-p)/2
                for i,v in enumerate(obs):
                    assert v==sum(w*flip**(i^j).bit_count()*(1-flip)**(r-1-(i^j).bit_count())
                                  for j,w in enumerate(full))
    print("all intermediate X paths and noisy channels checked through r=4")
