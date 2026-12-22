"""Exact search for the cubic seven-form complex. Positive ranks only."""
from pathlib import Path
from itertools import combinations, permutations, product
import json,time,sys
import numpy as np
import seven_quartic_probe as q
from free_tensor_fixtures import fixtures
ROOT=q.ROOT
GROWS={}
def grow(r):
    if r not in GROWS:
        a=np.zeros((11,)*r+(32,),dtype=np.int64)
        for I in combinations(range(11),r):
            row=q.s@q.C@q.gm(I)
            for J in permutations(I):a[J]=q.sign(J)*row
        GROWS[r]=a
    return GROWS[r]

def graphs(degrees,forbidden=()):
    forbidden=set(forbidden)
    def rec(rem,i,edges):
        while i<len(rem) and rem[i]==0:i+=1
        if i==len(rem):yield edges;return
        targets=[j for j in range(i+1,len(rem)) if rem[j] and (i,j) not in forbidden]
        def distribute(k,left,rr,ee):
            if k==len(targets):
                if left==0:
                    rr=rr.copy();rr[i]=0
                    yield from rec(rr,i+1,ee)
                return
            j=targets[k]
            for n in range(min(left,rr[j])+1):
                r2=rr.copy();r2[j]-=n
                yield from distribute(k+1,left-n,r2,ee+[(i,j)]*n)
        yield from distribute(0,rem[i],rem.copy(),edges)
    for free,d in enumerate(degrees):
        if not d:continue
        rem=list(degrees);rem[free]-=1
        for edges in rec(rem,0,[]):
            labs=['']*len(degrees);labs[free]='a'
            for n,(i,j) in enumerate(edges):
                c=chr(ord('b')+n);labs[i]+=c;labs[j]+=c
            yield labs

def raw(it,data,F=None,R=None,S=None,W=None,DF=None):
    kind=it['kind'];labs=it['labels'];ranks=it['ranks']
    F=data['F'] if F is None else F
    if kind in ('FFW','FFDF'):
        p,r=ranks
        X=(data['W'] if W is None else W) if kind=='FFW' else (data['DF'] if DF is None else DF)
        labels=labs[:2]+['Z'+labs[2],'Z'+labs[3],'Z'+labs[4]+labs[5]]
        return q.contract(labels,[q.B[p],q.B[r],F,F,X])
    p,r,t=ranks;R=data['r'] if R is None else R;S=data['s'] if S is None else S
    labels=[labs[0],'Z'+labs[1],labs[2]+'M','Z'+labs[3]+'M',labs[4]+'N','Z'+labs[5]+'N']
    return q.contract(labels,[q.B[p],F,grow(r),R,grow(t),S])
def project(v):return np.einsum('ab,b,Zb->Za',q.B[2],q.eta,v,optimize=False)
def domain(it,data):
    v=raw(it,data)
    if it['kind']=='Frr':v-=raw(it,data,R=data['s'],S=data['r'])
    return project(v)

def derivative(it,data):
    kind=it['kind'];labs=it['labels'];ranks=it['ranks']
    if kind in ('FFW','FFDF'):
        p,r=ranks;X=data['W'] if kind=='FFW' else data['DF']
        DX=data['DW_r'] if kind=='FFW' else data['DDF_r']
        labels=labs[:2]+['Z'+labs[2],'Z'+labs[3],'Z'+labs[4]+labs[5]]
        ar=[q.B[p],q.B[r],data['F'],data['F'],X]
        out=np.zeros((len(X),11),dtype=np.int64)
        for j in (2,3,4):
            aa=list(ar);aa[j]=data['DF_r'] if j<4 else DX
            out+=q.contract(labels,aa)
        return np.concatenate([project(out).reshape(-1),np.zeros(out.size,dtype=np.int64)])
    E=data['Dr_W']+data['Dr_DF']
    one=raw(it,data,R=E,S=data['r'])-raw(it,data,R=data['r'],S=E)
    three=np.zeros_like(one)
    for perm in permutations(('r','s','t')):
        z=q.sign(tuple(('r','s','t').index(x) for x in perm))
        three+=z*raw(it,data,F=data['DF_'+perm[0]],R=data[perm[1]],S=data[perm[2]])
    return np.concatenate([project(one).reshape(-1),project(three).reshape(-1)])

def candidates(kind):
    if kind=='FFW':
        for p,r in [(2,5),(5,6)]:
            for labs in graphs([p,r,4,4,2,2],{(4,5)}):yield {'kind':kind,'ranks':[p,r],'labels':labs}
    elif kind=='FFDF':
        for p,r in [(2,2),(5,5),(2,6),(6,6)]:
            for labs in graphs([p,r,4,4,1,4],{(4,5)}):yield {'kind':kind,'ranks':[p,r],'labels':labs}
    else:
        for p,r,t in [(2,1,0),(5,0,0),(2,2,1),(2,3,0),(5,1,1),(5,2,0),(6,1,0),(6,2,1),(5,2,2)]:
            for labs in graphs([p,4,r,2,t,2],{(2,3),(4,5)}):yield {'kind':kind,'ranks':[p,r,t],'labels':labs}

def main():
    start=time.time();data,info=fixtures(40)
    saved=ROOT/'certificates/seven-cubic-basis.json'
    old=json.loads(saved.read_text())['patterns'] if saved.exists() else []
    patterns=[];values=[];allrows=[]
    for kind,target in [('FFW',11),('FFDF',28),('Frr',62)]:
        basis=[];vs=[];ps=[]
        for it in old:
            if it['kind']==kind:
                v=domain(it,data).reshape(-1);assert q.insert(v,basis)
                vs.append(v);ps.append(it)
        seen={tuple(it['ranks'])+tuple(it['labels']) for it in ps}
        for trial,it in enumerate(candidates(kind)):
            if len(basis)==target:break
            key=tuple(it['ranks'])+tuple(it['labels'])
            if key in seen:continue
            seen.add(key)
            try:v=domain(it,data).reshape(-1)
            except ValueError:continue
            if q.insert(v,basis):
                ps.append(it);vs.append(v)
                saved.write_text(json.dumps({'patterns':patterns+ps+[x for x in old if x['kind'] not in [z['kind'] for z in patterns+ps]],'fixture':info,'complete':False},indent=2)+'\n')
                print(kind,'basis',len(basis),'trial',trial,'sec',round(time.time()-start,2),flush=True)
        patterns+=ps;values+=vs;allrows.append([i for i,_ in basis])
        print(kind,'FINAL BASIS',len(basis),'of',target,flush=True)
        if len(basis)!=target:break
    saved.write_text(json.dumps({'patterns':patterns,'fixture':info,'sector_rows':allrows,'complete':len(patterns)==101},indent=2)+'\n')
    assert len(patterns)==101,('incomplete',len(patterns))
    qb=[];qs=[];cols=[]
    for j,it in enumerate(patterns):
        v=derivative(it,data);qs.append(v)
        if q.insert(v,qb):cols.append(j)
        print('cubic closure',j+1,'rank',len(qb),'sec',round(time.time()-start,2),flush=True)
    A=np.array(qs).T;rows=[i for i,_ in qb]
    det=q.detmod(A[np.ix_(rows,cols)])
    np.savez_compressed(ROOT/'certificates/seven-cubic-evaluations.npz',domain=np.array(values).T,closure=A)
    report={'domain_dimension':101,'closure_rank_lower_bound':len(qb),'minor_rows':rows,'minor_columns':cols,'determinant_mod_prime':det,'prime':q.P,'max_integer_bound':q.MAX_BOUND,'seconds':time.time()-start,'status':'OUTGOING LOWER RANK; combine with seven-cubic-incoming.json'}
    (ROOT/'certificates/seven-cubic-rank.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)
if __name__=='__main__':main()
