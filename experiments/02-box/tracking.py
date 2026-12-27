"""Trace connected zero surfaces in space and time for the zoomed event."""
from itertools import permutations,combinations
import json
from study import *

tri=list(combinations(range(5),3))
# Pairs of triangles on the same tetrahedral facet
left,right=np.array([(i,j) for i,j in combinations(range(10),2)
                     if len(set(tri[i])&set(tri[j]))==2]).T
def graph_count(edges):
    parent={}
    def root(a):
        while a!=parent[a]:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    for a,b in edges.tolist():
        parent.setdefault(a,a)
        parent.setdefault(b,b)
        parent[root(a)]=root(b)
    return len(set(root(a) for a in parent))

def slab(f):
    # f[t, component, x, y, z], with exactly two time slices.
    n=f.shape[-1]
    flags=np.zeros((n-1,)*3,dtype=np.uint8)
    for t,i,j,k in np.ndindex(2,2,2,2):
        a,b=f[t,:,i:i+n-1,j:j+n-1,k:k+n-1]
        flags|=((a<0).astype('uint8')+1)|(((b<0).astype('uint8')+1)<<2)
    i,j,k=np.where(flags==15)
    ids0=i*n*n+j*n+k
    pattern=np.array([[0,*np.cumsum(p)] for p in permutations([n**3,n*n,n,1])])
    ids=(ids0[:,None,None]+pattern[None,:,:]).reshape(-1,5)
    a,b=f.transpose(1,0,2,3,4).reshape(2,-1)
    # Each triangle hit becomes a vertex of a planar zero polygon.
    # Encode its three ordered grid indices as one unique integer.
    radix=2*n**3
    assert radix**3 < 2**63
    hits=np.full((len(ids),10),-1,dtype=np.int64)
    for j,(p,q,r) in enumerate(tri):
        x,y,z=ids[:,p],ids[:,q],ids[:,r]
        P=a[y]*b[z]-a[z]*b[y]
        Q=a[z]*b[x]-a[x]*b[z]
        R=a[x]*b[y]-a[y]*b[x]
        inside=((P>0)&(Q>0)&(R>0))|((P<0)&(Q<0)&(R<0))
        hits[inside,j]=((x[inside]*radix+y[inside])*radix+z[inside])
    size=(hits>=0).sum(1)
    assert np.all((size==0)|(size>=3))
    polygons=int((size!=0).sum())
    e,f=hits[:,left],hits[:,right]
    use=(e>=0)&(f>=0)
    assert np.array_equal(use.sum(1),size)
    pairs=np.sort(np.column_stack([e[use],f[use]]),axis=1)
    edges,mult=np.unique(pairs,axis=0,return_counts=True)
    assert np.all(mult<=2)
    border=edges[mult==1]
    # Every exposed edge has to be on an endpoint time slice.
    start=((border%radix)<n**3).all(1)
    end=((border//(radix**2))>=n**3).all(1)
    assert (start|end).all(), 'A curve left the zoom region'
    chi=len(np.unique(edges))-len(edges)+polygons
    return (graph_count(border[start]),graph_count(border[end]),graph_count(edges),chi)

def track(n,wr,strict=False):
    prefix='strict' if strict else 'clip'
    clip=np.load(HERE/f'{prefix}{n}.npz')
    movie,times,lo=clip['movie'],clip['times'],clip['lo']
    frames=[]
    for t,u in zip(times,movie):
        curves=sorted(components(u),key=lambda c:-c['length'])
        assert all(c['closed'] for c in curves)
        paths=[c['path']*(u.shape[-1]*float(clip['h'])/L)+lo for c in curves]
        frames.append([p.round(5).tolist() for p in paths])
    for k in range(len(times)-1):
        a,b,sheets,chi=slab(movie[k:k+2])
        assert (a,b)==(len(frames[k]),len(frames[k+1]))
        wr.writerow([n,round(times[k],3),round(times[k+1],3),a,b,sheets,chi])
        if a!=b or (a and (chi or sheets!=a)):
            print(n,round(times[k],3),round(times[k+1],3),a,'->',b,'sheets',sheets,'Euler',chi)
    if n==256:
        filename='strict_paths.json' if strict else 'paths.json'
        (HERE/filename).write_text(json.dumps(dict(times=times.round(3).tolist(),frames=frames),separators=(',',':')))
if __name__=='__main__':
    build()
    for strict,filename in [(False,'event.csv'),(True,'strict_event.csv')]:
        with open(HERE/filename,'w',newline='') as out:
            wr=csv.writer(out)
            wr.writerow('sites_per_axis start_time end_time loops_at_start loops_at_end connected_sheets euler_characteristic'.split())
            for n in (64,128,256):track(n,wr,strict)
