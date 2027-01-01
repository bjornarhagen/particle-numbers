"""Independent normal-mode computation of the two response coefficients."""
from math import pi,sin,cos


def project(n):
    d=27
    pulses=[[(10,2),(14,-2),(64,-2),(68,2)],
            [(21,-1),(25,1),(75,1),(79,-1)]]
    result=[[0.,0.],[0.,0.]]
    for k in range(1,n+1):
        w=pi*k/d
        shape=[sin(9*w),sin(18*w)]
        def response(t):
            if t==0:
                return (1-sin(w)/w)/w**2
            return sin(w*t)/w*(sin(w/2)/(w/2))**2
        for j in range(2):
            for i in range(2):
                a=sum(r*s*response(t-u) for t,r in pulses[j] for u,s in pulses[i] if t>=u)
                result[j][i]-=2*shape[i]*shape[j]*a/d
        assert all(abs(sum(q*cos(w*t) for t,q in row))<1e-9 and
                   abs(sum(q*sin(w*t) for t,q in row))<1e-9 for row in pulses)
    return result


if __name__=="__main__":
    for n in (54,540,5400,27000):
        q=project(n)
        defect=max(abs(q[i][j]-int(i!=j)) for i in range(2) for j in range(2))
        print(n,"mode truncation",round(defect,8),"cross",round(q[0][1],8))
    assert defect<.002
