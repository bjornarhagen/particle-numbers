"""Exact ranks of observed rows from an eight-name source."""
from fractions import Fraction as F
from ring_positive_eight import table8
from ring_eight_readings import basis


def donor(T,i,j):
    return T[i][j][i]/(1+(i==j))


def rows(T,p):
    I = range(8)
    data = [[1]*8]
    for z in (0,1,5,6):
        data.append([10+p*(donor(T,i,z)+donor(T,0,z)) for i in I])
    for x in (1,3):
        data.append([76+4*p*p*donor(T,7,i)*donor(T,7,x)
                     +4*p*sum(T[i][x][j]*donor(T,7,j) for j in I) for i in I])
    return data


if __name__ == "__main__":
    for p in (0,F(1,5),F(1)):
        A,B = (rows(table8(w),p) for w in (0,F(1,1000)))
        assert A==B
        assert len(basis(A[:5]))==(5 if p else 1)
        assert len(basis(A))==(7 if p else 1)
        assert all(a[1]+a[2]==a[3]+a[4] for a in A)
        print("retention, ranks",p,len(basis(A[:5])),len(basis(A)))
    print("X3 minus X4 at Z",A[-1][3]-A[-1][4])
