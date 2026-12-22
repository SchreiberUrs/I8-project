"""Complete eight-dimensional stationary homogeneous sextic space, modulo a good prime."""
from A0010_modstate import *
from A0010_thin import odd_basis,weight4
from A0010_modfast import nrm
from A0010_sew import F as Rat
from collections import Counter,defaultdict
from time import process_time
def canon(k,x):
    if k in 'sTC':return nrm(k,x)
    if k=='D':
        a,b,c,d,e=np.unravel_index(x,(6,)*5)
        return int(np.ravel_multi_index((min(a,b),max(a,b),min(c,e),d,max(c,e)),(6,)*5))
    if k=='E':
        m,p,q=np.unravel_index(x,(6,36,36));u,v=sorted((nrm('s',p),nrm('s',q)))
        return int(np.ravel_multi_index((m,u,v),(6,36,36)))
    raise KeyError(k)
@cache
def perms(k,tag):
    return tuple(canon(k,int(z)) for z in V.C.pm(tag))
@cache
def model():
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    ker=[[Rat(v) for v in r] for r in json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    tables=V.J.tables();starts=np.cumsum([0]+list(map(len,tables))).tolist()
    raw=defaultdict(dict);ids=set()
    for b in range(3):
        for i,(deg,tab) in enumerate(tables[b]):
            co=np.array([F.red((u[starts[b]+i]+u[starts[4-b]+i])/2) for u in ker],np.int64)
            if not np.any(co):continue
            seq=[(k,perms(k,tuple(tag))) for k,tag in tab]
            for h in range(720):
                ss=tuple(sorted(v[h] for k,v in seq if k=='s'))
                vv=[(k,v[h]) for k,v in seq if k!='s'];sign=1
                if b==1:
                    pp=[]
                    for x,y in zip(vv[::2],vv[1::2]):
                        if x==y:sign=0;break
                        if x>y:sign=-sign
                        pp.append(tuple(sorted((x,y))))
                    if not sign:continue
                    ids.update(vv);key=(ss,tuple(sorted(pp)))
                else:
                    ids.update(vv);key=(ss,tuple(sorted(vv)))
                dic=raw[b,deg]
                if key in dic:dic[key]+=co*sign
                else:dic[key]=co*sign
    out={bd:[(ss,vs,(u%P)) for (ss,vs),u in v.items() if np.any(u%P)] for bd,v in raw.items()}
    return out,sorted(ids)
def describe():
    tab,ids=model()
    print('features',Counter(k for k,i in ids),'monomials',{str(k):len(v) for k,v in tab.items()},flush=True)
    for (b,d),ls in tab.items():
        if d<2:continue
        if b==1:pp={p for s,vs,u in ls for p in vs}
        else:pp={p for s,vs,u in ls for p in (vs[:len(vs)//2],vs[len(vs)//2:])}
        print('pairs',b,d,len(pp),flush=True)
if __name__=='__main__':describe()

