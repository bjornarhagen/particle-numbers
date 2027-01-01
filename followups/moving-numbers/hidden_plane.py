"""Recover a common reading as a null direction of observed product differences."""
import numpy as np
from blind_readers import solve, experiment, dot


def shared(table,other,unit):
    rows=[unit]
    for left,right in zip(table,other):
        for a,b in zip(left,right):
            row=tuple(v-u for u,v in zip(a,b))
            if np.linalg.matrix_rank(np.asarray(rows+[row],float))>len(rows):
                rows.append(row)
    if len(rows)!=3:
        raise ValueError("need independent changes")
    w=solve(rows,(1,0,0))
    for law in (table,other):
        for i,line in enumerate(law):
            for j,y in enumerate(line):
                if dot(w,y)!=w[i]*w[j]:
                    raise ValueError("not multiplicative")
    return w,rows


if __name__=="__main__":
    for B in (((1,0,1),(1,1,-1),(1,0,2)),((2,1,-2),(-1,1,1),(1,-1,1))):
        unit=solve(B,(1,0,0))
        A,_=experiment(B,0)
        C,_=experiment(B,1)
        w,rows=shared(A,C,unit)
        assert w==B[0]
        print("common weights",*w,"smallest singular value",round(np.linalg.svd(np.asarray(rows,float),compute_uv=False)[-1],6))
    try:
        shared(A,A,unit)
        raise AssertionError("missing intervention")
    except ValueError as err:
        print("unchanged table",err)
