"""Extra comparison. With bias=1 the local potential is |u|^4/4 - u_x + constant."""
from study import *

def run(args):
    seed,n,s=args
    return simulate(args,bias=1.,times=(T if n==64 else T[:12]))

if __name__=='__main__':
    build()
    assert not components(Box(FIRST,64,0.,1.).at(64))
    tasks=[(FIRST+j,n,a) for n,r in [(64,32),(128,8)] for a in (1.,1.8) for j in range(r)]
    with ProcessPoolExecutor(max_workers=int(os.environ.get('WORKERS','5'))) as pool,open(HERE/'one_minimum.csv','w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('seed sites_per_axis speed time open_strands closed_loops interior_loops verified_loops largest_verified_span total_line_length flipped_interior'.split())
        for i,rows in enumerate(pool.map(run,tasks)):
            wr.writerows(rows)
            f.flush()
            if i%8==7:print('Completed',i+1,flush=True)
