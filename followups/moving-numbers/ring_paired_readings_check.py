"""Compare symmetric controls. Recover internal coordinates by subtraction."""
from fractions import Fraction as F
from ring_positive_eight import table8, basis
from ring_six_readings import donor


def contrast(T,z,x,p):
    def L(i,t):
        return (76+4*p*p*donor(T,z,i)*donor(T,z,t)
                +4*p*sum(T[i][t][j]*donor(T,z,j) for j in range(8)))
    return [L(i,x+1)-L(i,x) for i in range(8)]


if __name__=="__main__":
    for p in (F(1),F(1,10)):
        for x,k in [(1,5),(3,6)]:
            target = [v[k] for v in basis()]
            gains = {}
            for w in [0,F(1,1000)]:
                T = table8(w)
                for z in range(8):
                    c = contrast(T,z,x,p)
                    assert c==[c[x+1]*v for v in target]
                    assert gains.setdefault(z,c[x+1])==c[x+1]
            best = max(gains,key=lambda a:abs(gains[a]))
            assert best==7 and bool(gains[0])==(x==3)
            print(p,x,"best",best,"error factors best, Z, E",
                  [round(float(2/abs(gains[z])),6) if gains[z] else 'blind' for z in (best,7,0)])
