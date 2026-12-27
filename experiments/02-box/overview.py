import csv
import sys
from collections import defaultdict
from pathlib import Path
data=defaultdict(list)
for row in csv.DictReader(open(Path(__file__).with_name(sys.argv[1] if len(sys.argv)>1 else 'study.csv'))):
    data[int(row['sites_per_axis']),float(row['speed'])].append({k:float(v) if v else None for k,v in row.items()})
for lab,rows in data.items():
    print(lab,'runs w/ loop',len(set(v['seed'] for v in rows if v['verified_loops'])),'seeds',len(set(v['seed'] for v in rows)))
    for t in (1,2,3,4,6,8,10,12,16,20,24,32,48,64):
        vs=[v for v in rows if v['time']==t]
        if vs:print(t,'with loop',sum(v['verified_loops']>0 for v in vs),'all/large/verified/open',*[sum(int(v[k]) for v in vs) for k in ('closed_loops','interior_loops','verified_loops','open_strands')],'maxspan',max(v['largest_verified_span'] for v in vs))
    print('Examples',[(int(d['seed'])-20261220,int(d['time']),d['largest_verified_span']) for d in sorted((x for x in rows if x['largest_verified_span']),key=lambda x:-x['largest_verified_span'])[:4]])
