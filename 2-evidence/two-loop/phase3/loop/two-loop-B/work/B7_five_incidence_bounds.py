"""Use every soft-factor filtration separately to bound differential ranks on the exact pages."""
from B7_five_relative_windows import *
from collections import deque
def before(x,y):
    h,i,ks,k=x;hh,ii,ls,l=y
    return hh==h+1 and ii<=i and all(t==s and all(a<=b for a,b in zip(u,v)) for (t,u),(s,v) in zip(ks,ls))
def maxflow(edges,capacities):
    cap=dict(capacities);ne={k:[] for k in capacities};s='start';t='end';ne[s]=[];ne[t]=[]
    def edge(i,j,v):
        ne[i].append(j);ne[j].append(i);cap[i,j]=v;cap[j,i]=0
    for k,c in capacities.items():
        if k[0]==2:edge(k,t,c)
        else:edge(s,k,c)
    for u,v in edges:edge(u,v,sum(capacities.values()))
    out=0
    while True:
        q=deque([s]);p={s:s}
        while q and t not in p:
            a=q.popleft()
            for b in ne[a]:
                if b not in p and cap[a,b]>0:p[b]=a;q.append(b)
        if t not in p:break
        v=t;z=sum(capacities.values())
        while v!=s:
            u=p[v];z=min(z,cap[u,v]);v=u
        v=t
        while v!=s:
            u=p[v];cap[u,v]-=z;cap[v,u]+=z;v=u
        out+=z
    return out
def bounds(rows):
    ds=concise(rows);mid=[x for x in rows if x[0]==2];outs=[x for x in rows if x[0]!=2]
    es=[(x[:3],y[:3]) for x in outs for y in mid if before(x,y) or before(y,x)]
    def call(x):return maxflow([(a,b) for a,b in es if a in x and b in x],x)
    cap={x[:3]:x[3] for x in rows};tot=call(cap)
    single=[(x,call({k:v for k,v in cap.items() if k[0]!=2 or k==x[:3]})) for x in mid]
    return ds,ds[1]-tot,[(x,x[3]-m) for x,m in single if x[3]>m]
def run_many(st):
    ws=tuple(map(int,st));keys=sorted(set(ws));terms=[(Leg(w,w,False),ws.count(w)) for w in keys]
    groups=[[2,3,4] if w==0 else range(max(0,2-w),w+5) for w in keys];data=[]
    for r in product(*groups):
        cut=dict(zip([g for g,m in terms],r));rows,L,ps=window(terms,cut);dims,lo,forced=bounds(rows)
        data.append(dict(cuts=r,rows=rows,dimensions=dims,lower=lo,forced=forced,period=L,primes=ps))
        if lo>=max(z['lower'] for z in data):print(st,r,dims,lo,flush=True)
    p=R/f'B7-five-incidence-{st}.json';p.write_text(json.dumps(dict(data=data,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_relative_windows.py')}),separators=(',',':'))+'\n')
    print('DONE',st,max(a['lower'] for a in data),min(a['dimensions'][1] for a in data),sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:run_many(s)
