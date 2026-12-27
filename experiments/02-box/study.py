"""Reproduce formation counts at both resolutions, plus a transverse test."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
from field import *
from concurrent.futures import ProcessPoolExecutor
import csv
T=list(range(1,17))+[20,24,32,48,64]
FIRST=20261221
def trilinear(u,pts):
    n=u.shape[-1]
    xyz=pts*(n/L)-.5
    ijk=np.floor(xyz).astype(int)
    assert ijk.min()>=0 and ijk.max()<n-1
    fraction=xyz-ijk
    value=np.zeros((2,)+pts.shape[:-1])
    for offset in np.ndindex(2,2,2):
        i,j,k=np.moveaxis(ijk+np.array(offset),-1,0)
        value+=u[:,i,j,k]*np.prod(np.where(offset,fraction,1-fraction),axis=-1)
    return value[0]+1j*value[1]
def circles(u,paths,radius=.55):
    if not paths:return []
    pts=[]
    for path in paths:
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(path,axis=0),axis=1))]
        pos=(np.arange(5)+.321)*s[-1]/5
        def point(a):
            return np.stack([np.interp(a%s[-1],s,p) for p in path.T],axis=1)
        tangent=point(pos+.25)-point(pos-.25)
        tangent/=np.linalg.norm(tangent,axis=1)[:,None]
        e=np.cross(tangent,np.eye(3)[np.argmin(abs(tangent),axis=1)])
        e/=np.linalg.norm(e,axis=1)[:,None]
        other=np.cross(tangent,e)
        angle=np.arange(48)*np.pi/24
        pts.append(point(pos)[:,None,:]+radius*(np.cos(angle)[:,None]*e[:,None,:]+np.sin(angle)[:,None]*other[:,None,:]))
    val=trilinear(u,np.array(pts))
    dphi=np.angle(np.roll(val,-1,axis=-1)*np.conj(val))
    w=np.sum(dphi,axis=-1)/(2*np.pi)
    good=(abs(w-1)<1e-6).all(axis=1)|(abs(w+1)<1e-6).all(axis=1)
    return good & (np.max(abs(dphi),axis=(1,2))<.9*np.pi)
def simulate(args,bias=0.,times=None):
    seed,N,strength=args
    box=Box(seed,N,strength,bias)
    rows=[]
    if times is None:times=T if N==64 else T[:18]
    for t in times:
        u=box.at(t); cc=components(u)
        assert np.isfinite(u).all()
        loops=[c for c in cc if c['interior']]
        check=circles(u,[c['path'] for c in loops])
        good=[c for c,w in zip(loops,check) if w]
        reverse=sum(c['interior'] for c in components(u,True)) if t in (3,4,8,16,24,64) else ''
        rows.append([seed,N,strength,t,len(cc)-sum(c['closed'] for c in cc),sum(c['closed'] for c in cc),len(loops),len(good),round(max([c['span'] for c in good],default=0),5),round(sum(c['length'] for c in cc),5),reverse])
    return rows
def controls():
    n=64; x,y,z=np.meshgrid(*[((np.arange(n)+.5)*L/n)-15.87]*3,indexing='ij')
    for mirror in (False,True):
        assert components(np.array([np.ones_like(x),0*x]),mirror)==[]
        line=components(np.array([x+.14,y-.19]),mirror)
        assert len(line)==1 and not line[0]['closed']
        u=np.array([(x-.14)**2+(y+.19)**2-16,z+.07])
        ring=components(u,mirror)
        assert len(ring)==1 and ring[0]['interior'] and abs(ring[0]['length']-8*np.pi)<.2
        assert circles(u,[ring[0]['path']])[0]
    flat=Box(FIRST,strength=0); assert not components(flat.at(64))
    print('Detector checks passed.',flush=True)
if __name__=='__main__':
    build();controls()
    tasks=[(FIRST+s,64,a) for a in [1.,.8,.6] for s in range(32)]+[(FIRST+s,128,a) for a in [1.,.8,.6] for s in range(8)]
    with ProcessPoolExecutor(max_workers=int(os.environ.get('WORKERS','5'))) as pool,open(HERE/'study.csv','w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('seed sites_per_axis speed time open_strands closed_loops interior_loops verified_loops largest_verified_span total_line_length flipped_interior'.split())
        for i,rows in enumerate(pool.map(simulate,tasks)):
            wr.writerows(rows); f.flush()
            if i%8==7: print('Finished',i+1,'of',len(tasks),flush=True)
