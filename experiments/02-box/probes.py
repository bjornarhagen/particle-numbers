"""Record the field's actual turns without selecting the answer in advance."""
from study import *

def measure(u,p,radius=.16):
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    def point(a):
        return np.stack([np.interp(a%arc[-1],arc,q) for q in p.T],axis=1)
    s=(np.arange(5)+.321)*arc[-1]/5
    delta=min(.15,arc[-1]*.06)
    t=point(s+delta)-point(s-delta)
    t/=np.linalg.norm(t,axis=1)[:,None]
    e=np.cross(t,np.eye(3)[np.argmin(abs(t),axis=1)])
    e/=np.linalg.norm(e,axis=1)[:,None]
    f=np.cross(t,e)
    theta=2*np.pi*np.arange(96)/96
    pts=point(s)[:,None,:]+radius*(np.cos(theta)[:,None]*e[:,None,:]+np.sin(theta)[:,None]*f[:,None,:])
    scale=L/(.125*u.shape[-1])
    v=trilinear(u,pts*scale)
    step=np.angle(np.roll(v,-1,axis=1)*v.conj())
    turns=step.sum(axis=1)/(2*np.pi)
    return [round(x,7) for x in turns],float(np.max(abs(step))/np.pi),float(abs(v).min())

if __name__=='__main__':
    build()
    with open(HERE/'probes.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow('model time rank_by_length length span turn1 turn2 turn3 turn4 turn5 maximum_step_over_pi minimum_amplitude'.split())
        for pre,label in [('clip','any'),('strict','one')]:
            d=np.load(HERE/f'{pre}256.npz')
            for time,u in zip(d['times'],d['movie']):
                for rank,c in enumerate(sorted(components(u),key=lambda x:-x['length']),1):
                    scale=u.shape[-1]*.125/L
                    turns,step,mag=measure(u,c['path']*scale)
                    w.writerow([label,round(time,3),rank,round(c['length']*scale,6),round(c['span']*scale,6),*turns,round(step,7),round(mag,9)])
