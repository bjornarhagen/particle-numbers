"""All ordered triples of multiplication matrices in one enumeration by bit pattern."""
import numpy as np


def census():
    code=np.arange(4096)
    t=np.zeros((4096,3,3,3),dtype=np.int16)
    t[:,0]=np.eye(3,dtype=int)
    t[:,:,0]=np.eye(3,dtype=int)
    t[:,1:,1:]=((code[:,None]>>np.arange(12))&1).reshape(-1,2,2,3)
    left=np.einsum("nabj,njcd->nabcd",t,t)
    right=np.einsum("nbcj,najd->nabcd",t,t)
    assoc=(left==right).all(axis=(1,2,3,4))
    mix=t.any(axis=1).all(axis=(1,2)) & t.any(axis=2).all(axis=(1,2))
    return t,assoc,mix


if __name__=="__main__":
    t,a,m=census()
    assert [int(a.sum()),int(m.sum()),int((a&m).sum())]==[46,700,13]
    kept=t[a&m]
    perm=[0,2,1]
    swapped=kept[:,perm][:,:,perm][:,:,:,perm]
    fixed=(swapped==kept).all(axis=(1,2,3))
    print("independent survivors, fixed by exchange, label classes",len(kept),int(fixed.sum()),
          (len(kept)+int(fixed.sum()))//2)
    assert np.all(kept==kept.swapaxes(1,2))
    assert int(fixed.sum())==1
