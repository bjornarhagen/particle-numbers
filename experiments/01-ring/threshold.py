"""Test the out-of-plane stiffness predicted by linearization."""
from follow import write_table
from experiment import *
def main():
    u=np.pad(np.load('base1.npz')['u'],((0,0),(0,0),(0,1)))
    D=stats(u,1)[0]
    n=u.shape[1]
    v=np.zeros_like(u)
    v[:,:,2]=1e-4
    step=L/n
    crit=4*np.sin(np.pi*np.round(D)/n)**2/step**2
    print('predicted thresholds and counts',np.unique(crit,return_counts=True))
    penalty=.020
    out=[]
    for a,b in zip(np.array_split(u,25),np.array_split(v,25)):
        # Save checkpoints every 2 units until time 150 for the growth test.
        y=simulate(a,b,1,list(range(2,151,2))+[400],penalty)
        peak=np.sqrt(np.mean(y[:,:-1,:,2]**2,axis=-1)).max(axis=-1)
        meter,rough,minimum=stats(y[:,-1],1)
        out.append(np.c_[peak,meter,rough,minimum])
    metrics=np.vstack(out)
    write_table('restoring_force.csv','D_before threshold peak_rms_z_through150 D400 rms_gradient400 min_length400',np.c_[D,crit,metrics])
    for k in range(4):
        selected=metrics[np.abs(np.round(D))==k]
        if not len(selected): continue
        print(k,len(selected),selected.min(axis=0),selected.max(axis=0),np.unique(np.round(selected[:,1],3),return_counts=True))
    print('large tilt prediction matches',np.count_nonzero((crit>penalty)==(metrics[:,0]>.1)))
if __name__=='__main__':main()
