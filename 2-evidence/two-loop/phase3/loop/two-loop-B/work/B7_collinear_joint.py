"""Add true physical SO5 couplings to the seven-wave W20 joint collinear maps."""
import sys, json
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
import B5_soft_tate_weights
from flint import nmod_mat

W=Path(__file__).resolve().parent
ARCH=Path(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work')
sys.path.insert(0,str(ARCH))
import seven_collinear_joint as T
import seven_noncartan_hooks as H
A,J=T.A,T.J
Q=J.p
J.B.prime=Q
def witness(cols):
    if not cols:return [],0
    x=J.np.array([c['sketch'] for c in cols],dtype=J.np.int64).T
    js,rs,_=J.B.pivs(x)
    if len(js)!=len(cols):return [],0
    det=int(nmod_mat(x[rs].tolist(),Q).det())
    assert det
    return rs,det

def run(w):
    p=W/f'B7-collinear-joint-{w[0]}-{w[1]}.json'
    base=ARCH/'seven-joint-batch'/f'{w[0]}-{w[1]}.json'
    old=json.loads(base.read_bytes());cv=old['columns']
    goal=old['m6']+old['m7']-T.outgoing(w)
    assert witness(cv)[0]
    inputs=[Path(__file__),base,ARCH/'seven_collinear_joint.py',ARCH/'seven_collinear_tertiary_test.py',
            ARCH/'seven_physical_coupling.py',ARCH/'seven-rank-one-characters.json',ARCH/'seven_noncartan_hooks.py']
    if p.exists():
        doc=json.loads(p.read_bytes()); assert doc['inputs']=={f.name:sha256(f.read_bytes()).hexdigest() for f in inputs}
        cv=doc['columns'];done=doc['tested_corrected']
    else:done=0
    for idx,(s,blockdata) in enumerate(candidates(w)):
        if idx<done:continue
        block=blockdata()
        # Independent true highest test at the Borel-open frame for each candidate.
        v,dv=A.E.evalblock(block,J.Y);v,dv,den=A.E.qtop(v,dv,J.Y,normalize='scale')
        for short,acts in ((False,((3,2,1),(0,1,-1))),(True,((1,4,-1),(4,3,1)))):
            high=A.M.H(v,short)
            for dst,src,sign in acts:
                for a in range(4):
                    if J.Y[src][a]:
                        for k,x in dv[4*dst+a].items():A.M.add(high,k,sign*J.Y[src][a]*x)
            assert not high
        jets=J.evaljets(block);fac=pow(den%Q,-1,Q)
        for i,ds in enumerate([v]+dv):
            assert {k:int(z[0,i]) for k,z in jets.items() if z[0,i]}=={k:int(x*fac%Q) for k,x in ds.items() if x%Q}
        prim,sec=J.tertiary(jets,4,6,False)
        col=T.sketch(prim,4*old['m6']+8)+T.sketch(sec,4*old['m7']+12)
        cand=dict(s,sketch=col);rs,det=witness(cv+[cand])
        if rs:cv=cv+[cand]
        rs,det=witness(cv)
        doc=dict(so5=w,prime=Q,rank=len(cv),target=goal,tested_corrected=idx+1,rows=rs,minor=det,columns=cv,
                 inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in inputs})
        p.write_text(json.dumps(doc,separators=(',',':'))+'\n')
        print(w,idx+1,'rank',len(cv),'target',goal,flush=True)
        if len(cv)==goal:return

def candidates(w):
    for _,_,_,lam,pi,sig,pm,sm,n in H.specs(4,w):
        for si,s in enumerate(A.highest(lam,sig,4,6)):
            for pj,pol in enumerate(A.P.highest(lam,pi,pm)):
                for ci,terms in enumerate(H.K.highest_pairs(pol,s,pi,sig,w,n)[0]):
                    yield dict(lam=lam,pi=pi,sigma=sig,spin=si,polynomial=pj,physical_coupling=ci),lambda t=terms:H.K.paired_terms(t)

if __name__=='__main__':
    w=tuple(map(int,sys.argv[1:3]))
    run(w)
