"""Test every released high column against the hook, jointly across three transverse weights."""
from collections import Counter
from itertools import combinations_with_replacement
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
from B11_contacts import W,CHI,SLOTS,PAIRS,charge,digest
from B11_fibre import BASIS,weight,masks_for,low_basis,transfer,rank_rows,mod
P=1009
def upper_by_weight():
    E=np.eye(3,dtype=int)
    roots=[tuple(a-b) for i,a in enumerate(E) for j,b in enumerate(E) if i!=j]
    dim=Counter({(0,0,0):1})
    for multiplicity in (2,3):
        ws=roots+[(0,0,0)]*multiplicity
        for a,b in combinations_with_replacement(ws,2):
            dim[tuple(x+y for x,y in zip(a,b))]+=1
    return dim
def det_mod(M,p):
    A=M.copy()%p;d=1
    for i in range(len(A)):
        j=next(j for j in range(i,len(A)) if A[j,i])
        if i!=j:A[[i,j]]=A[[j,i]];d=-d
        q=int(A[i,i]);d=d*q%p
        s=A[i]*pow(q,-1,p)%p
        A[i+1:]=(A[i+1:]-A[i+1:,i,None]*s)%p
    return d%p
def main():
    seed=89801;p=P
    src=W/f'B11-high-labels-{seed}-{p}.npz';data=np.load(src)
    benchmark=W/'B11-hook-components.json'
    d=json.loads(benchmark.read_bytes())
    occ=[(4,4,0,0),(5,5,1,1),(6,6,0,0)]
    hook={int(m):mod(z,p) for t in occ for m,z in d['exact_components'][str(t)]['values'].items()}
    masks=sum([masks_for(t) for t in occ],[])
    assert all(m in masks for m in hook)
    actual=[];universal=[];nkind=[];labels=[]
    for kind,slots in [('symmetric',SLOTS),('alternating',PAIRS),('scalar',[()])]:
        B,H=low_basis(kind,p)
        pol=data[kind]
        if kind=='symmetric':
            ms=np.array([1+(a!=b) for a,b in slots])
            pol=pol*ms[None,:,None]*ms[None,None,:]%p
        q=charge(slots)
        pairs=[(i,j) for i in range(len(slots)) for j in range(i,len(slots)) if q[i]==q[j]]
        _,trans=transfer(B,H,masks,p,pairs)
        coeff=np.stack([pol[:,i,j] for i,j in pairs],axis=1)
        actual.extend(coeff@trans%p)
        for row,(i,j) in zip(trans,pairs):
            if q[i]==0:
                universal.append(row);labels.append([kind,list(slots[i]),list(slots[j])])
        nkind.append(len(pol))
        print(kind,len(pairs),len(pol),flush=True)
    weights=[weight(m) for m in masks];zero=np.array([sum(w)==0 for w in weights])
    Y=np.array(actual);U=np.array(universal)
    v=np.array([hook.get(m,0) for m in masks])
    assert not np.any(v[~zero]) and not np.any(U[:,~zero])
    ranks={}
    for select in [np.ones(len(v),dtype=bool),zero]:
        desc='all' if select.all() else 'zero_total_charge'
        ranks[desc]=[len(rank_rows(M,p)[0]) for M in (Y[:,select],np.vstack((Y[:,select],v[select])))]
    i0,cols=rank_rows(U[:,zero],p);i1,cols1=rank_rows(np.vstack((U[:,zero],v[zero])),p)
    assert len(i0)==82 and len(i1)==83
    cap=upper_by_weight();assert sum(cap.values())==82
    blocks={}
    for w in sorted(set(weights)):
        if sum(w):continue
        idx=np.array([j for j,wt in enumerate(weights) if w==wt]);U0=U[:,idx]
        A=np.vstack((U0,v[idx]));rows,cs=rank_rows(A,p);r= len(rank_rows(U0,p)[0])
        assert r<=cap[w]
        if len(rows)>cap[w]:
            assert rows[-1]==len(U) and r==cap[w]
            M=A[rows][:,cs]
            blocks[str(w)]=dict(maximum_lower_dim=cap[w],rows=[labels[i] for i in rows[:-1]],
                masks=[int(masks[idx[i]]) for i in cs],matrix_mod_1009=M.tolist(),minor_mod_1009=det_mod(M,p))
    assert blocks
    out=W/'B11-restore.json';binfile=W/'B11-high-components.npz'
    np.savez_compressed(binfile,masks=np.array(masks),corrections=Y,universal=U,hook=v)
    files=[Path(__file__),W/'B11_fibre.py',W/'B11_contacts.py',W/'B11_rotation.py',src,benchmark,BASIS]
    out.write_text(json.dumps(dict(seed=seed,prime=p,flavour_occupancies=occ,dimensions=nkind,coordinates=len(masks),
        zero_charge_coordinates=int(sum(zero)),actual_ranks=ranks,universal_zero_charge_ranks=[len(i0),len(i1)],
        rational_domain_upper=82,extremal_minor_blocks=blocks,stored=binfile.name,storage_sha256=digest(binfile),
        inputs={f.name:digest(f) for f in files}),indent=2)+'\n',encoding='utf-8')
    print(ranks,len(i0),len(i1),[(k,s['maximum_lower_dim'],s['minor_mod_1009']) for k,s in blocks.items()],digest(out),flush=True)
if __name__=='__main__':main()
