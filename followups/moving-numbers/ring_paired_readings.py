"""Reconstruct an observable arithmetic from six normalized coefficients."""
from fractions import Fraction as F
from ring_positive_eight import table8, solve, basis
from ring_six_readings import rows


def inverse(p):
    # g = sum_j c_j row_j. Drop the fourth X equation then check it as well.
    A = rows(table8(0),p)
    matrix = list(zip(*A))
    keep = (0,1,2,3,5,6,7)
    for label,target in zip("mlpquahv",zip(*basis())):
        if label=="u":
            continue
        c = solve([matrix[i] for i in keep],[target[i] for i in keep])
        assert all(sum(x*y for x,y in zip(col,c))==v for col,v in zip(matrix,target))
        yield label,c


if __name__=="__main__":
    for p in (F(1),F(1,10)):
        for label,c in inverse(p):
            loss = sum(map(abs,c[1:]))
            if label in ('a','h'):
                assert loss>0
                assert sum(abs(v) for v in c[1:])==sum(
                    v*(1 if v>0 else -1) for v in c[1:])
            print(p,label,round(float(loss),7))
