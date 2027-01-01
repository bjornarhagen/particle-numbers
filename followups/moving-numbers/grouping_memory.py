"""Exact support over all parse trees by splitting at the final product."""
from fibonacci_memory import fibs


def supports(limit):
    f=fibs(limit)
    out=[set(),{1}]
    for n in range(2,limit+1):
        s=set()
        for j in range(1,n):
            k=n-j
            s.update(f[j-1]*b+(f[k-1]-f[k])*a+f[j]*f[k]
                     for a in out[j] for b in out[k])
        out.append(s)
    return out


def tree(n,a):
    f=fibs(n)
    assert n>=3 and f[n-2]<=a<=2*f[n-2]
    if n<6:
        return {
            3:{1:"(A(AA))",2:"((AA)A)"},
            4:{1:"((AA)(AA))",2:"((A(AA))A)"},
            5:{2:"(A(A(A(AA))))",3:"(((A(AA))A)A)",4:"(((AA)(AA))A)"}
        }[n][a]
    b=a-f[n-2]
    if b>=f[n-4]:
        return "("+tree(n-1,f[n]-a)+"A)"
    k=f[n-5]
    return "("+tree(3,2 if b<=k else 1)+tree(n-3,k+b if b<=k else b)+")"


if __name__=="__main__":
    limit=22
    f=fibs(limit)
    out=supports(limit)
    for n in range(3,limit+1):
        assert out[n]==set(range(f[n-2],2*f[n-2]+1))
        if n in (3,4,5,6,12,18,22):
            print("length, min A, max A, states",n,min(out[n]),max(out[n]),len(out[n]))
