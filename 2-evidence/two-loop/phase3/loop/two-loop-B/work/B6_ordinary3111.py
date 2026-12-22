"""Ordinary polarized 3111 tests from two singly shifted Spin(7) dual scalars."""
from B6_ordinary_3321 import *
from B6_split_to_unit import read3111
from B6_normal import do,sortrows
from math import gcd
from functools import reduce
import inspect
W=Path(__file__).parent
# Share the checked connection, replacing only the three physical hole ceilings.
def ordinary(z):
    src=inspect.getsource(row)
    assert src.count('caps=(2,2,4)')==1
    ctx=dict(row.__globals__);exec(src.replace('caps=(2,2,4)','caps=(2,6,6)'),ctx)
    return ctx['row'](z)
def degrees(k):
    return tuple(sum((2*(int((k>>(8*f+2*j))&3)==2)+int(((k>>(8*f+2*j))&3) in (0,3))) for f in range(4)) for j in range(4))
def build():
    rr=read3111()
    for r,z in enumerate(rr):
        rows=ordinary(z)
        for i,d in enumerate(rows):
            a=np.array(sorted(d.items()),dtype=np.int64).reshape(-1,2);np.save(W/f'B6-3111-r{r}-c{i}.npy',a,allow_pickle=False)
        print('ordinary',r,len(z),[len(d) for d in rows],flush=True)
def project():
    result=[]
    for r in range(2):
        raw=[{int(k):int(v) for k,v in np.load(W/f'B6-3111-r{r}-c{i}.npy')} for i in range(6)]
        co={};ds={}
        def store(key,a,den):
            cc=sortrows(a);g=reduce(gcd,(abs(v) for z in cc for v in z.values()),den)
            ds[key]=den//g;co[key]=[{k:v//g for k,v in z.items()} for z in cc]
        for c,(j,n,name) in enumerate([(0,1,'psi0'),(0,2,'lowgrav0'),(1,5,'psi1'),(2,1,'psi2'),(3,1,'psi3')]):
            d,a=do(raw[c],j,n,'raise');store(name,a,840*d)
        from collections import defaultdict
        from fractions import Fraction as Rat
        blocks=defaultdict(dict);pool=[Counter() for j in range(4)]
        for k,v in raw[-1].items():blocks[degrees(k)][k]=v
        for deg,e in blocks.items():
            assert deg[0]==8 and sum(deg)==20;de=840
            for j,n in enumerate((6,2,2),1):
                if deg[j]!=n:continue
                d,a=do(e,j,n,'raise')
                for k,v in a.items():pool[j][k]+=Rat(v,d*de)
                d,e=do(e,j,n,'physical');de*=d
            assert not e,(r,deg,'nonzero physical norm')
        from math import lcm
        for j in range(1,4):
            den=lcm(*(x.denominator for x in pool[j].values()))
            store('grav'+str(j),{k:int(v*den) for k,v in pool[j].items() if v},den)
        result.append(dict(denominators=ds,channels=co))
        print('normal',r,{k:[len(y) for y in v] for k,v in co.items()},flush=True)
    (W/'B6-3111-coherent.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
if __name__=='__main__':build();project()

