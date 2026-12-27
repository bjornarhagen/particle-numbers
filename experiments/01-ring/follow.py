"""Extra tests and raw data export, run after experiment.py."""
from experiment import *
def tilt_test(plane,vaxis):
    u=np.pad(plane,((0,0),(0,0),(0,1)))
    # The same +0.0001 velocity kick at every location. The controls span
    # the plane even when stored in a 3-component array.
    v=np.zeros_like(u)
    v[:,:,vaxis]=1e-4
    t=simulate(u,v,1,[40,100,200,400])
    ds,rg,amp=stats(t,1)
    print('kick axis',vaxis,'max final roughness',rg[:,-1].max(),'max abs meter',np.max(abs(ds[:,-1])),'minimum magnitude',amp.min())
    return np.c_[ds,rg[:,-1],amp[:,-1]]
def write_table(path,header,values):
    with open(HERE/path,'w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['trial',*header.split()])
        for i,arr in enumerate(values):w.writerow([i+1,*[format(v,'.12g') for v in arr]])
def main():
    combined=[]
    for s,label in [(1,'closed'),(0,'cut'),(-1,'half')]:
        base=np.load('base'+str(s)+'.npz')
        a=base['a']
        print(label,'max abs',abs(a[:,3]).max(),'initial percentiles',np.percentile(a[:,0],[10,50,90]))
        write_table(label+'.csv','D1 D8 D320 D400 rms_gradient400 min_length400',a)
        combined.append(a[:,3])
    b=np.load('base1.npz')
    plane=b['u']
    control=tilt_test(plane,0)
    tilt=tilt_test(plane,2)
    print('control max deviation',max(abs(control[:,3]-combined[0])),'out-of-plane max residual',max(abs(tilt[:,3])))
    write_table('kicks.csv','D_before in_D40 in_D100 in_D200 in_D400 in_rms_gradient400 in_min_length400 out_D40 out_D100 out_D200 out_D400 out_rms_gradient400 out_min_length400',np.c_[combined[0],control,tilt])
    fine=[]
    for i,s in enumerate((1,0,-1)):
        _,b=batch(1000,512,s)
        fine.append(b[:,3])
        print('agreement to .01',sum(abs(fine[-1]-combined[i])<.01))
    write_table('resolution.csv','closed256 cut256 half256 closed512 cut512 half512',np.column_stack(combined+fine))
if __name__=='__main__':main()
