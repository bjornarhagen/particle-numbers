"""Compare the count recurrence with literal six-table encounters."""
from itertools import product
from random_orientation import histories
from six_receiver import collide


if __name__=="__main__":
    cases=0
    for a,b in ((1,1),(1,2),(2,2),(3,5)):
        for n in range(11):
            live={}
            for sequence in product(((1,2),(2,1)),repeat=n):
                x=(0,a,b,0)
                for j,k in sequence:
                    if min(x[1:3])==0:
                        break
                    x=collide(x,j,k)
                if min(x[1:3]):
                    h=x[1:3]
                    live[h]=live.get(h,0)+1
                cases+=1
            assert live==histories(a,b,n)
    print("literal histories",cases)
