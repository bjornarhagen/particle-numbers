"""Trace the same +2 pattern under all three matched nudges."""
from experiment import *
def main():
    data=np.load('base1.npz')
    i=np.flatnonzero(np.rint(data['a'][:,3])==2)[0]
    u=np.pad(data['u'][i:i+1],((0,0),(0,0),(0,1)))
    v=np.zeros_like(u)
    v[:,:,2]=np.random.Generator(np.random.PCG64(SEED+1)).normal(0,1e-4,(1000,256))[i]
    spans=np.arange(401)
    result=[]
    for kick,k in [(v[:,:,[2,1,0]],0),(v,.020),(v,0)]:
        y=simulate(u,kick,1,spans,k)[0]
        d=stats(y,1)[0]
        # Keep all 256 sites to compute D. Store every 16th arrow for playback.
        result.append(np.c_[d,y[:,::16,:].reshape(len(spans),-1)])
        print('Trial',i+1,'meter at start and finish',d[0],d[-1])
    names=['flat','weak','free']
    with open(HERE/'replay.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['condition','t','D']+[str(a)+str(b) for b in range(16) for a in 'xyz'])
        for label,row in zip(names,result):
            for t,vectors in enumerate(row):
                w.writerow([label,t,*[format(v,'.7g') for v in vectors]])
if __name__=='__main__':main()
