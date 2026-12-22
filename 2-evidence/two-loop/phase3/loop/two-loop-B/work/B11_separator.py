"""Replay the three-coordinate obstruction integrally, including independent source signs and parity."""
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
from B11_contacts import W,CHI,PAIRS,SLOTS,digest
from B11_fibre import DB,seed,word_vectors,pattern,masks_for,weight,mod,rank_rows
from B11_later import parity
from B11_hook_exact import qt
M=(3342387,15926067,11739447); ELL=(-4,3,-7)
def rational_seed(kind):
    datum=DB[kind]
    V=word_vectors(seed(kind,(0,5)),datum['words'])
    G=[[Q(x) for x in row] for row in datum['inverse']]
    result=[]
    for m in M:
        ls,rs,co=pattern(m)
        total=Q(0)
        for l,r,c in zip(ls,rs,co):
            a=[(i,v[int(l)]) for i,v in enumerate(V) if int(l) in v]
            b=[(i,v[int(r)]) for i,v in enumerate(V) if int(r) in v]
            total+=Q(int(c),64)*sum(z*t*G[i][j] for i,z in a for j,t in b)
        result.append(total)
    return result
def main():
    base=[rational_seed(k) for k in ('symmetric','alternating')]
    assert base==[[Q(3,160),Q(9,80),Q(3,80)],[Q(13,32),Q(1,4),Q(-1,8)]]
    assert all(sum(a*b for a,b in zip(ELL,row))==0 for row in base)
    z=np.load(W/'B11-high-components.npz');ms=[int(m) for m in z['masks']];ix=[ms.index(m) for m in M]
    assert np.all((z['corrections'][:,ix]@ELL)%1009==0)
    ref=json.loads((W/'B11-hook-reference.json').read_bytes())
    exacts={};compared=0
    highgroups=((4,4,0,0),(5,5,1,1),(6,6,0,0))
    for file in ('B11-hook-components.json','B11-physical-hook.json'):
        d=json.loads((W/file).read_bytes())['exact_components']
        high={int(m):Q(c) for o in highgroups for m,c in d[str(o)]['values'].items()}
        v=[high[m] for m in M];read=sum(c*a for c,a in zip(ELL,v));det=Q(str(qt([*base,v]).det()))
        assert det and read
        a=np.array([mod(high.get(m,0),1009) for m in ms]);zero=np.array([sum(weight(m))==0 for m in ms]);assert not np.any(a[~zero])
        mat=z['corrections'];u=z['universal']
        ranks={key:[len(rank_rows(e[:,s],1009)[0]),len(rank_rows(np.vstack((e,a))[:,s],1009)[0])] for key,e,s in (
            ('actual_all',mat,np.ones(len(a),dtype=bool)),('actual_total_zero',mat,zero),('universal_total_zero',u,zero))}
        assert ranks['universal_total_zero']==[82,83]
        for occ in ((5,5,1,1),(6,6,0,0)):
            for m in masks_for(occ):
                n,s=parity(m)
                assert high.get(m,0)==s*high.get(n,0)
        if file=='B11-hook-components.json':
            refhi={int(m):x for part in ref['high'].values() for m,x in part.items()}
            for m in ms:
                assert mod(high.get(m,0),1009)==refhi.get(m,0);compared+=1
            for occ in ((3,3,1,1),(4,4,2,2)):
                small={int(m):Q(z) for m,z in d[str(occ)]['values'].items()}
                for m in masks_for(occ):
                    if weight(m)==(2,0,-2):
                        assert mod(small.get(m,0),1009)==ref['angular_two_weight'].get(str(m),0);compared+=1
        exacts[file]=dict(three_values=list(map(str,v)),functional=str(read),determinant=str(det),ranks=ranks,
            residue={str(p):dict(components=[mod(x,p) for x in v],functional=mod(read,p),minor=mod(det,p)) for p in (1009,1013,65537)})
    deps=[Path(__file__),W/'B11_fibre.py',W/'B11_later.py',W/'B11-hook-reference.json',W/'B11-high-components.npz',
          W/'B11-hook-components.json',W/'B11-physical-hook.json',CHI/'work/angular-couplings/chiral-bases.json']
    dst=W/'B11-separator.json'
    dst.write_text(json.dumps(dict(three_masks=M,weight=[2,0,-2],annihilator=ELL,lower_seed_rows=[list(map(str,v)) for v in base],
        actual_columns_paired=403,independent_masks_checked_including_zeros=compared,high_middle_and_six_parity_checks=2*(1296+1),
        exact_witnesses=exacts,inputs={f.name:digest(f) for f in deps}),indent=2)+'\n',encoding='utf-8')
    print(compared,[x['residue']['1009'] for x in exacts.values()],digest(dst),flush=True)
if __name__=='__main__':main()

