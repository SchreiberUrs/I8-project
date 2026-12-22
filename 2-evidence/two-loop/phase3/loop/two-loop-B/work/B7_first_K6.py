"""Exact ordinary dual H2 for fixed K=6 at first nonminimal velocity order."""
import os,sys
from functools import cache
os.environ.setdefault('I8_TATE_PRIME','1000003')
key=sys.argv[1];names={'R':'raised','M':'extra','3':'large','2':'mid','1':'small','0':'zero'}
os.environ['I8_TATE_LEGS']=','.join(names[k] for k in key)
import B5_soft_tate_weights as T
from B7_k3_first import frame,charge,W,Path,json,sha256,B
from B5_soft_tate_rational import output,configs,multiplicity,weightlist
T.mod=lambda k,d:frame(d,True) if k=='raised' else B.mod(k,d)
T.diff=lambda k,d:charge(d,True) if k=='raised' else B.diff(k,d)
dims=[sum(multiplicity(t,a) for t in configs(i) for a in weightlist[i]) for i in (1,2,3)]
print('dims',key,dims,flush=True);ranks=[]
for i in (1,2):
    ranks.append(output(i).rank());print(key,i,ranks[-1],flush=True)
h=dims[1]-sum(ranks);assert h>=0
p=W/f'B7-K6-{key}.json';p.write_text(json.dumps(dict(key=key,dims=dims,ranks=ranks,H1=h,inputs={x.name:sha256(x.read_bytes()).hexdigest() for x in (Path(__file__),W/'B7_k3_first.py',W/'B5_soft_tate_rational.py')}),indent=1)+'\n')
print('true H1',key,h,sha256(p.read_bytes()).hexdigest(),flush=True)
