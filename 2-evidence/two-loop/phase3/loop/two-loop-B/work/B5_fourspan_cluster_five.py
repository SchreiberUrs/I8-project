"""Matched multiple-label polynomial evaluations on the same split four-span flags."""
import sys,json,random
from collections import defaultdict
import numpy as np
import B5_fourspan_cluster as C
from B5_fourspan_joint import retarget
M,L,F,P=C.M,C.L,C.F,C.P
class Eval(M.Mixed):
    def __init__(self,nu,forms,N,fac):
        self.nu=nu;self.n=N;self.fac=fac;self.form=forms
        self.keys=sorted({k for row in forms for f in row for k in f});self.profiles=defaultdict(list)
        for idx,key in enumerate(self.keys):
            masks=tuple((s&7,s>>3) for s in key)
            prof=tuple((2+x.bit_count(),2+y.bit_count()) for x,y in masks)
            self.profiles[prof].append((idx,masks))
        self.maps=np.array([[[col.get(k,0) for k in self.keys] for col in row] for row in forms],dtype=np.int64)
def main(N=12,lim=160,verify=0):
    group=M.order[5:];prior=M.order[:5];names=[''.join(map(str,n)) for n in group]
    ws=[w for w in C.weights(group[:3]) if tuple(-x for x in w[::-1])<=w or w in ((1,1,-2),(2,1,-3),(1,-2,-3))]
    rows=[[] for _ in group];copies=[len(L.E.fibre(n)) for n in group]
    for w in ws:
        d,sc=C.projections(w,prior,group)
        for i,nu in enumerate(group):
            rows[i].extend(sc[nu] if nu in sc else [[{} for _ in range(copies[i])] for _ in range(d)])
    print('cluster',N,len(rows[0]),flush=True)
    fac=M.tables(N);mats=[Eval(nu,f,N,fac) for nu,f in zip(group,rows)]
    ext=[]
    for name,spec in [('330','pmp'),('411','ppm')]:
        rec=json.loads((F.root/('B5-4D-'+name+'-'+spec+'.json')).read_bytes())
        ext.append((tuple(map(int,name)),tuple(1 if x=='p' else -1 for x in spec),rec['cap']+3))
    tab=F.fixture(max(n for _,_,n in ext))
    extmaps=[]
    for nu,e,n in ext:
        from functools import cache
        wt=tuple(sorted((a*b for a,b in zip(nu,e)),reverse=True))
        d,regs=C.projections(wt,prior,group)
        ix=next(i for i,row in enumerate(regs[nu]) if row[0])
        u=regs[nu][ix][0];assert len(u)==1
        coeff=next(iter(u.values()))
        print('extremal row',nu,wt,ix,coeff,flush=True)
        for q in group[:3]:
            if q!=nu and q in regs:assert all(not f for f in regs[q][ix])
        import inspect
        scope=dict(vars(M));exec(inspect.getsource(M.tables).replace('range(89801,89801+n)','range(62241,62241+n)'),scope)
        fac1=scope['tables'](n)
        extmaps.append({q:Eval(q,[[{k:v*pow(coeff,-1,P)%P for k,v in col.items()} for col in regs[q][ix]]],n,fac1) for q in group if q in regs and any(regs[q][ix])})
    scheck=[0,0]
    def row(j,c):
        f=mats[j].evaluate(c);others=[]
        for k,(nu,e,n) in enumerate(ext):
            if j>=3 and group[j] in extmaps[k]:
                others.append(extmaps[k][group[j]].evaluate(c));continue
            z=None
            if group[j]==nu and (t:=retarget(nu,c,e)) is not None:z=F.evaluate(F.terms(t),c[2],tab)
            if z is None:others.append(np.zeros((len(f),n),dtype=np.int64))
            else:
                assert len(f)==1
                # Verify the physical conversion of the pure extremal flag and its PBW row on the first graph.
                if scheck[k]<3 and np.any(z[:n]):
                    test=extmaps[k][nu].evaluate(c)
                    assert np.array_equal(test[0],z[:n]),(nu,test[0,:4],z[:4])
                    scheck[k]+=1
                others.append(z[:n].reshape(1,-1))
        return np.column_stack([f,*others])
    dest=F.root/('B5-4D-cluster-five-'+str(N)+'.json')
    rec=json.loads(dest.read_bytes()) if dest.exists() else dict(flags=N,weights=ws,columns=[],tried=0)
    piv={};by=[0]*len(group)
    def add(v):
        for k,z in piv.items():
            if v[k]:v=(v-v[k]*z)%P
        nz=np.flatnonzero(v)
        if not len(nz):return
        k=int(nz[0]);d=int(v[k]);piv[k]=v*pow(d,-1,P)%P;return [k,d]
    for col in rec['columns']:
        j=col['label'];m=row(j,col['tensor'])
        for i,k,d in col['pivots']:
            assert add(m[i])==[k,d]
            by[j]+=1
    if verify:return sum(by)
    seen=set();base=[[] for _ in group]
    receipts=[['mixed2-321-6','mixed-321-2'],['mixed-330-3','mixed2-330-9'],['mixed-411-10']]
    for j,rs in enumerate(receipts):
        for r in rs:
            t=json.loads((F.root/('B5-4D-'+r+'.json')).read_bytes())
            for v in t['columns']:
                c=v['tensor'];key=(j,str(c))
                if key not in seen:base[j].append(c);seen.add(key)
    rng=random.Random(981458);pool=[]
    prev=json.loads((F.root/('B5-4D-cluster-'+str(N)+'.json')).read_bytes())
    for col in prev['columns']:
        j=col['label'];pool.append((j,col['tensor']))
    # Use the stored reference list before higher labels to preserve independent previous columns.
    nprev=len(pool)
    for t in range(lim):
        for j in (3,4):
            nu=group[j]
            signs=[s for s in C.product((1,-1),repeat=3) if sum(x*y for x,y in zip(s,nu))%4==0]
            c=F.candidate(nu,rng.choice(signs),rng)
            if c is not None and len(c[0])-len(c[2])<12:pool.append((j,c))
    for s,(j,c) in enumerate(pool):
        if s<rec['tried']:continue
        pp=[]
        for i,v in enumerate(row(j,c)):
            d=add(v)
            if d:pp.append([i,*d]);by[j]+=1
        if pp:rec['columns'].append(dict(label=j,tensor=c,pivots=pp))
        if s in (nprev-1,) or s%20==0 or s==len(pool)-1:
            rec['tried']=s+1;dest.write_text(json.dumps(rec,separators=(',',':')))
            print('cluster',s,sum(by),by,flush=True)
    return sum(by)
if __name__=='__main__':print(main(*map(int,sys.argv[1:])),flush=True)
