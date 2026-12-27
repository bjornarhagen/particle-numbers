"""A separate sensitivity check using a spatially random out-of-plane impulse."""
from follow import write_table
from experiment import *
def main():
    u=np.pad(np.load('base1.npz')['u'],((0,0),(0,0),(0,1)))
    v=np.zeros_like(u)
    v[:,:,2]=np.random.Generator(np.random.PCG64(SEED+1)).normal(0,1e-4,u.shape[:2])
    D=stats(u,1)[0]
    a=[]
    for k in [0,.020,-1]:
        # -1 is a flag for the matched in-plane control.
        kick=v if k>=0 else v[:,:,[2,1,0]]
        t=simulate(u,kick,1,[400],max(0,k))[:,0]
        meter,rough,minimum=stats(t,1)
        a.append(np.c_[meter,rough,minimum])
        for j in range(4):
            ix=(abs(np.round(D))==j)
            if not ix.any(): continue
            print(k,j,ix.sum(),np.unique(meter[ix].round(3),return_counts=True),abs(rough[ix]).max())
    write_table('random_kick.csv','D_before free_D400 free_rms_gradient400 free_min_length400 weak_D400 weak_rms_gradient400 weak_min_length400 flat_D400 flat_rms_gradient400 flat_min_length400',np.c_[D,a[0],a[1],a[2]])
if __name__=='__main__':main()
