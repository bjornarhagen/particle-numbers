"""Independent grid and numerical right-bath recovery, checking every product."""
import numpy as np


if __name__=="__main__":
    for base in (2,3):
        count=found=0
        miss=1.
        worst=0.
        for start in range(0,base**12,base**8):
            numbers=np.arange(start,start+base**8)
            t=np.zeros((len(numbers),3,3,3))
            t[:,0]=t[:,:,0]=np.eye(3)
            t[:,1:,1:]=((numbers[:,None]//(base**np.arange(12)))%base).reshape(-1,2,2,3)
            t=t[t.any(axis=1).all(axis=(1,2)) & t.any(axis=2).all(axis=(1,2))]
            if not len(t):
                continue
            count+=len(t)
            # Multiply by a different strictly positive packet, now on the right.
            a=t[:,:,0]+2*t[:,:,1]+3*t[:,:,2]
            w=np.ones((len(t),3,1))
            for step in range(76):
                w=a@w
                w=w/w[:,:1]
            errors=np.max(abs((t@w[:,None]).squeeze(-1)-w@w.transpose(0,2,1)),axis=(1,2))
            ok=errors<1.e-8
            found+=int(ok.sum())
            if ok.any():
                worst=max(worst,errors[ok].max())
            if (~ok).any():
                miss=min(miss,errors[~ok].min())
        print("right-bath check",base,count,found,"min rejected residual","%.3g"%miss)
        assert (count,found)==({2:(700,18),3:(243936,439)}[base])
        assert worst<1e-9 and miss>1e-7
