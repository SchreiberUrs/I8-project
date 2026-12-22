"""Audit characteristic-zero bounds on all W20 nonsoft collinear SO5 multiplicities."""
from pathlib import Path
from hashlib import sha256
import json
import B5_soft_tate_weights
from flint import nmod_mat, fmpq_mat
from fractions import Fraction

W=Path(__file__).resolve().parent
ARC=Path(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work')
inputs={}
def load(p):
    d=p.read_bytes();inputs[str(p)]=sha256(d).hexdigest()
    return json.loads(d)
def dim(w):
    a,b=w
    n=(2*a+3)*(2*b+1)*(a+b+2)*(a-b+1)
    assert n%6==0
    return n//6

def rank(p,prime):
    v=load(p)
    if 'selected_minor' in v:
        D=fmpq_mat(v['selected_minor']).det()
        assert D
        return len(v['selected_minor'])
    cols=[r['sketch'] for r in v['columns']]
    if not cols:assert v['rank']==0;return 0
    rows=v.get('rows')
    if rows is None:
        E,rank0=nmod_mat(cols,prime).rref()
        assert rank0==len(cols)
        rows=[next(j for j in range(E.ncols()) if E[i,j]) for i in range(rank0)]
    assert len(cols)==v['rank']==len(rows)
    D=int(nmod_mat([[c[i] for c in cols] for i in rows],prime).det())
    recorded=v.get('det_mod_prime',v.get('minor'))
    assert D and (recorded is None or D in {recorded,-recorded%prime}),(p,D)
    return len(cols)
def run():
    ch=load(ARC/'seven-rank-one-characters.json');qs=(2,4,6,7,9)
    mult={q:{tuple(r['highest']):r['multiplicity'] for r in ch[str(q)]['branches']} for q in qs}
    assert all(sum(dim(w)*m for w,m in mult[q].items())==ch[str(q)]['dimension'] for q in qs)
    shapes=sorted(set(mult[6])|set(mult[7]));out=[]
    for a,b in shapes:
        w=(a,b);m2,m4,m6,m7,m9=[mult[q].get(w,0) for q in qs]
        tag=f'{a}-{b}';pri={}
        for q in (4,7):
            hits=[]
            for p in (ARC/f'seven-rank-one-hook-q{q}-{tag}.json',ARC/'seven-hook-batch'/f'q{q}-{tag}.json',ARC/'seven-physical-noncartan-batch'/f'q{q}-{tag}.json'):
                if p.exists():hits.append(rank(p,1000003))
            pri[q]=max(hits,default=0)
        path=ARC/'seven-joint-batch'/f'{tag}.json'
        jt=rank(path,1009) if path.exists() else 0
        new=W/f'B7-collinear-joint-{tag}.json'
        if new.exists():jt=max(jt,rank(new,1009))
        # A rational simultaneous map has components primary, then a linear
        # extension of the secondary. Its restriction on the actual primary
        # kernel gives the secondary. The primary rank plus that restriction
        # bounds the observed joint rank below, even with different sketches.
        if w==(6,6):
            r=load(ARC/'seven-collinear-tertiary-6-6.json')
            assert r['value']%r['prime']!=0 and m6==0 and m7==1
            jt=max(jt,1)
        if w==(8,0):
            r=load(ARC/'seven-80-orbit-tertiary.json')
            assert r['primary']==m6==3 and r['reads'][0]['read']%r['prime'] and m7==1
            jt=max(jt,4)
        ub=m6+m7-max(jt,pri[4])-pri[7];assert ub>=0
        if w==(8,1):
            rec=load(ARC/'seven-exact-incoming-8-1.json')
            assert rec['domain_complete'] and rec['image_rank']==5 and ub==1
        out.append(dict(type=w,m5=[m2,m4,m6,m7,m9],q4_primary_lower=pri[4],joint_lower=jt,
                        q7_outgoing_lower=pri[7],universal_upper=ub,after_matched_exclusion=0 if w==(8,1) else ub,dimension=dim(w)))
    raw=sum((r['m5'][2]+r['m5'][3])*r['dimension'] for r in out)
    upper=sum(r['universal_upper']*r['dimension'] for r in out)
    consistent=sum(r['after_matched_exclusion']*r['dimension'] for r in out)
    doc=dict(graded_multiplicities=out,initial_dimension=raw,universal_upper=upper,
             consistent_after_matched_hook=consistent,inputs=inputs)
    p=W/'B7-collinear-census.json';p.write_text(json.dumps(doc,indent=1)+'\n')
    print('initial, filtered bound, after WZ hook',raw,upper,consistent,flush=True)
    print('zero',[r['type'] for r in out if not r['universal_upper']],flush=True)
    print('nonzero upper',[(r['type'],r['universal_upper']) for r in out if r['universal_upper']],flush=True)

if __name__=='__main__':run()
