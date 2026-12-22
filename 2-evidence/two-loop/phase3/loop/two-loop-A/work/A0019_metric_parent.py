"""Test genuine nine-field ambient actions against the complete signed upper.

Each action uses 2 metric fields, 7 three-forms, one 11-volume, the metric,
and 20 ordinary derivatives. All seven form labels are Bose symmetrized.
Only the charged-plus-neutral metric current can occupy the second metric
slot. Its other eight slots are singletons, including the screened rigid
metric variation on the charged spin wave. Integer-divided reductions use
the finite prime solely to certify nonzero rational pairings.
"""
from ast import literal_eval
from fractions import Fraction
from itertools import permutations, combinations
from math import prod
from pathlib import Path
from random import Random
from time import perf_counter
import gzip
import json
import sys
import physical_gravitino_cut
import numpy as np
from A0012_onepoint_upper import chart, vp
from A0012_top_waves import form
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
P=1009
PERMS=np.array(list(permutations(range(7))),dtype=np.intp)
EPS=list(permutations(range(4)))
SIGN={v:(-1)**sum(v[i]>v[j] for i in range(4) for j in range(i+1,4)) for v in EPS}


def residue(value,p):
    q=Fraction(value)
    return (q.numerator % p)*pow(q.denominator,-1,p)%p


def generate(p):
    controls()
    h=np.array(chart()[0],dtype=np.int64)
    points=h[:8,:4]
    fixtures,weights=vp.load_public()
    ids=[j for j,w in enumerate(weights) if w]
    where={j:i for i,j in enumerate(ids)}
    n=len(ids)
    forms=np.zeros((n,8,4,4),dtype=np.int64)
    for z,j in enumerate(ids):
        for i in range(8):
            f=form(h[i].tolist(),tuple(fixtures[j][2][i])+(0,))[1][1]
            for a,b in combinations(range(4),2):
                mask=(1<<(a+5))|(1<<(b+5))|(1<<9)
                forms[z,i,a,b]=int(f.get(mask,0))
                forms[z,i,b,a]=-forms[z,i,a,b]
    elems=np.einsum('fiab,ja,kb->fijk',forms,points,points)%p
    cov=np.einsum('fiab,jb->fija',forms,points)%p
    wedge=np.zeros((n,8,8),dtype=np.int64)
    for a,b,c,d in EPS:
        wedge+=SIGN[a,b,c,d]*forms[:,:,a,b,None]*forms[:,None,:,c,d]
    wedge%=p
    det4=np.zeros((8,8,8,8),dtype=np.int64)
    for a,b,c,d in EPS:
        det4+=SIGN[a,b,c,d]*np.einsum('i,j,k,l->ijkl',points[:,a],points[:,b],points[:,c],points[:,d])
    # H' pairs one tensor index with e0 and the other with a neutral momentum.
    # Project derivative vectors to the horizontal complement of p_s on each
    # slot of H_{b,i}, since C(p_s,v,k)=p_s[4] F(v-v[4]p_s/p_s[4],k).
    metric=np.zeros((n,8,8,4,4),dtype=np.int64)
    data=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
    signed_records=0
    with gzip.open(ROOT/'A0012-upper-payload-231.jsonl.gz','rt',encoding='ascii') as f:
        for line in f:
            j,o,a,coeff,bos,spin=json.loads(line)
            if signed_records%100==0: controls()
            signed_records+=1
            state=data[4*o+a]
            z=where[j]
            ps=h[9-o]
            assert abs(ps[4])==1
            hu=np.zeros(5,dtype=np.int64)
            for key,val in state['physical']['H']:
                u,v=literal_eval(key)
                assert 5<=u<10 and v==10
                hu[u-5]=residue(val,p)
            dx=points@hu[:4]%p
            proj=np.zeros((4,5),dtype=np.int64)
            proj[:4,:4]=np.eye(4,dtype=np.int64)
            proj[:,4]=-ps[:4]*ps[4]
            for m,(tag,scale,wave) in bos:
                if tag!='H' or m.bit_count()!=1: continue
                i=m.bit_length()-1
                g=np.zeros((5,5),dtype=np.int64)
                for index,value in wave:
                    u,v=divmod(index,11)
                    if u<5 and v<5: g[u,v]=g[v,u]=value%p
                g=proj@g@proj.T%p
                co=residue(coeff,p)*residue(scale,p)%p*int(ps[4])**7%p
                metric[z,i]=(metric[z,i]+dx[:,None,None]*g*co)%p
    assert signed_records==1848 and np.any(metric)
    return dict(ids=np.array(ids),elems=elems,cov=cov,wedge=wedge,det4=det4,metric=metric,points=points,forms=forms)


def fixture_recipe(seed):
    rng=Random(seed)
    # Ordered C slots are 0..6. C0 supplies all three volume indices,
    # C1 the other two. C2 and C3 take the two open metric indices.
    x=rng.randrange(7)
    det=tuple(rng.sample(range(7),4))
    a,b=[rng.choice([x for x in range(7) if x!=j]) for j in (2,3)]
    pairs=[tuple(rng.sample([x for x in range(7) if x!=j],2)) for j in (4,5,6)]
    return x,det,a,b,pairs


def evaluate(z,recipe,p):
    x,det,a,b,pairs=recipe
    E,V,W,G,M=(z[k] for k in ('elems','cov','wedge','det4','metric'))
    total=0
    blocks=[]
    for omitted in range(8):
        controls()
        rem=np.array([i for i in range(8) if i!=omitted])
        I=rem[PERMS].T
        d=G[tuple(I[j] for j in det)]
        # Geometric zeros do not depend on the polarizations.
        use=np.flatnonzero(d)
        R=I[:,use]
        v=d[use]
        for offset in range(0,len(R.T),256):
            J=R[:,offset:offset+256]
            vals=W[:,J[0],J[1]]*v[offset:offset+256]%p
            for k,(u1,u2) in zip((4,5,6),pairs):
                vals=vals*E[:,J[k],J[u1],J[u2]]%p
            vc=V[:,J[2],J[a],:]
            vd=V[:,J[3],J[b],:]
            # np.einsum sees at most 16 products of three residues per entry.
            g=np.einsum('fra,frab,frb->fr',vc,M[:,omitted,J[x]],vd,optimize=False)%p
            total=(total+int((vals*g%p).sum()))%p
        blocks.append(total)
    return total,[(v-(blocks[i-1] if i else 0))%p for i,v in enumerate(blocks)]


def main():
    global P
    p=int(sys.argv[1]) if len(sys.argv)>1 else P
    start=perf_counter()
    cache=ROOT/f'A0019-metric-data-{p}.npz'
    if cache.exists():
        with np.load(cache) as f: z={k:f[k] for k in f.files}
    else:
        z=generate(p)
        np.savez_compressed(cache,**z)
    prepared=perf_counter()-start
    first=int(sys.argv[2]) if len(sys.argv)>2 else 0
    count=int(sys.argv[3]) if len(sys.argv)>3 else 6
    rows=[]
    for seed in range(first,first+count):
        controls()
        t=perf_counter()
        recipe=fixture_recipe(seed)
        value,blocks=evaluate(z,recipe,p)
        rows.append(dict(seed=seed,recipe=recipe,value=value,by_merged_neutral=blocks,seconds=perf_counter()-t))
        if value:break
    print(json.dumps(dict(prime=p,prepared_seconds=prepared,rows=rows,seconds=perf_counter()-start,
          metric_packet_nonzeros=int(np.count_nonzero(z['metric'])),
          normalization='common epsilon, antisymmetric component and Bose factors stripped; a unit change cannot affect nonvanishing over Q'),indent=2))

if __name__=='__main__': main()
