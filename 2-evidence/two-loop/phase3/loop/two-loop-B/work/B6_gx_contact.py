"""The 139-coefficient GX contact contribution, prior to its ten triple poles."""
from B6_fulltensor import *
from functools import cache
from collections import defaultdict
from A0010_sew import F as Rat
import B6_fulltensor as sf
import B6_extended as ex
from B6_allsextic import perms
@cache
def gxmodel():
    sol,_=V.V.inputs();tabs=V.J.tables();off=np.cumsum([0]+list(map(len,tabs))).tolist();raw=defaultdict(Counter);ids=set()
    for b in range(3):
        for j,(d,word) in enumerate(tabs[b]):
            coeff=(sol[off[b]+j]+sol[off[4-b]+j])/Rat(2)
            if not coeff:continue
            seq=[(k,perms(k,tuple(w))) for k,w in word]
            for i in range(720):
                s=tuple(sorted(v[i] for k,v in seq if k=='s'));vs=[(k,v[i]) for k,v in seq if k!='s'];sg=1
                if b==1:
                    pairs=[]
                    for x,y in zip(vs[::2],vs[1::2]):
                        if x==y:sg=0;break
                        if x>y:sg=-sg
                        pairs.append(tuple(sorted((x,y))))
                    if not sg:continue
                    key=tuple(sorted(pairs))
                else:key=tuple(sorted(vs))
                ids.update(vs);raw[b,d][s,key]+=sg*coeff
    out={bd:[(s,q,np.array([F.red(c)]+[0]*7,np.int64)) for (s,q),c in dic.items() if c] for bd,dic in raw.items()}
    return out,sorted(ids)
def install():
    sf.model=gxmodel;sf.plan.cache_clear()
def evaluate(L,R):
    install();return sf.evaluate(L,R)

