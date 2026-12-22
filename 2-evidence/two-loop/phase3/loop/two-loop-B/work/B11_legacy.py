"""Full polarization of the 119 earlier N/J bridges in the weight-20 symmetric family."""
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from zipfile import ZipFile
import json
import numpy as np
from B11_contacts import W,PROJ,CHI,SOURCE,PM,PERM,O,frame,exterior,masses,charge,digest
from seven_gram_symmetric_cartan import base_indices
from seven_gram_two_triples import fixture
ARCHIVE=PROJ/'I8-all-order-handoff-20261110.zip'
MEMBERS=('research/work/seven-gram-polarized-bridges.json','research/work/seven_gram_polarized_bridges.py',
    'research/work/seven_gram_cross_bridges.py','research/work/seven_gram_double_cross.py')
def compute(l,lab,patterns,base,p):
    n=len(lab);pairs=list(combinations_with_replacement(range(n),2));inv2=pow(2,-1,p)
    minor=np.array([exterior([*l,row],p) for row in lab])
    def faces(a,b,c):
        ret=[]
        for k in range(2):
            idx,sign=base_indices(a,b,c,k);ret.append(minor[:,idx]*sign%p)
        return ret
    x,y=faces(0,1,4);N=[]
    for d,e in ((2,3),(0,2)):
        f,g=faces(d,e,4)
        N.append(np.stack([((x[i]*g[k]-y[i]*f[k])+(x[k]*g[i]-y[k]*f[i]))*inv2%p for i,k in pairs]))
    x,y=faces(0,1,2);c=2*PM[:,2]
    J=(x[:,:,None]*l[:,c+1].T[None,:,:]-y[:,:,None]*l[:,c].T[None,:,:])%p
    dual=J@O%p;G=[]
    for seq in base:
        y=J[:,PERM(seq)]
        G.append(np.einsum('ipa,jpa->ijp',dual,y)%p)
    ma=masses(l,p);out=[]
    for kind,a,b,seq,edges in patterns:
        perm=PERM(seq);w=np.ones(5040,dtype=np.int64)
        for e in edges:w=w*ma[:,e]%p
        if kind=='N':
            A=N[a];B=N[b][:,perm]
            mat=((A*w%p)@B.T)%p
        else:
            assert kind=='J'
            A=G[a].reshape(n*n,5040);B=G[b][:,:,perm].reshape(n*n,5040)
            raw=(((A*w%p)@B.T)%p).reshape(n,n,n,n)
            mat=np.array([[(raw[i,j,k,t]+raw[k,j,i,t]+raw[i,t,k,j]+raw[k,t,i,j])*inv2*inv2%p for j,t in pairs] for i,k in pairs])
        out.append((mat+mat.T)*inv2%p)
    return np.stack(out),pairs
def main():
    with ZipFile(ARCHIVE) as z:
        data=json.loads(z.read(MEMBERS[0]))
        members={name:sha256(z.read(name)).hexdigest() for name in MEMBERS}
    r=data['patterns'];bases=data['base_pairs'];seed=data['seeds'][0]
    f=fixture(seed,True);m,ps=compute(f[2],f[3][4:6],r,bases,1009)
    i,j,k=ps.index((0,0)),ps.index((1,1)),ps.index((0,1))
    assert m[:,i,i].tolist()==data['matrix'][0]
    assert ((2*(m[:,i,j]+m[:,j,i])-4*m[:,k,k])%1009).tolist()==data['matrix'][len(data['seeds'])]
    results={};deps=[Path(__file__),W/'B11_contacts.py',SOURCE/'seven_gram_symmetric_cartan.py',SOURCE/'seven_gram_two_triples.py']
    for p in (1009,1013):
        l,lab,_=frame(89801,p)
        mat,ps=compute(l,lab,r,bases,p)
        q=charge(ps);bad=(q[:,None]!=q[None,:])
        c=np.count_nonzero(mat[:,bad],axis=1);assert not np.any(c)
        good=np.count_nonzero(mat,axis=(1,2));assert np.all(good)
        out=W/f'B11-historical-polarized-{p}.npz';np.savez_compressed(out,matrices=mat)
        results[str(p)]=dict(nonzero_by_column=good.tolist(),unequal_charge_nonzeros=c.tolist(),charged_diagonal_totals={
            str(v):int(np.count_nonzero(mat[:,q==v][:,:,q==v])) for v in (-2,0,2)},matrix=out.name,matrix_sha256=digest(out))
    dst=W/'B11-historical-polarized.json'
    dst.write_text(json.dumps(dict(patterns=dict(Counter(x[0] for x in r)),columns=len(r),first_archive_flag=seed,
        archive_projection_checks=2*len(r),physical_degree={'N':24,'J':24},charged_split_results=results,zip_members=members,
        inputs={s.name:digest(s) for s in deps}),indent=2)+'\n',encoding='utf-8')
    print(dict(Counter(x[0] for x in r)),[v['charged_diagonal_totals'] for v in results.values()],digest(dst),flush=True)
if __name__=='__main__':main()

