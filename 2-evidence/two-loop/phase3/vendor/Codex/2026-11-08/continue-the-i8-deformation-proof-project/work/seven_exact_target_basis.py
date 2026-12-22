"""Construct six exact true target basis vectors and their dual coordinates."""
from pathlib import Path
import json,pickle
from fractions import Fraction as F
import numpy as np
import seven_noncartan_hooks as H
from seven_exact_incoming import insert
A,B,K=H.A,H.B,H.K
root=Path(__file__).parent
def run():
    w=(8,1);eff=dict(A.C.effective((3,0,0,0)))
    specs=[]
    for lam in A.C.parts(10):
        hc=eff.get(tuple(x-lam[-1] for x in lam))
        if not hc:continue
        for s,sm in A.C.decompose(hc).items():
            for pi,pm in A.C.orbital(lam).items():
                n=A.C.tensor_char(pi,H.irr(s)).get(w,0)
                if n:
                    depth=pi[0]+s[0]-w[0]+sum(pi)+sum(s)-sum(w)
                    specs.append((depth,A.C.B.dimension(lam),lam,pi,s,pm,sm,n))
    piv={};cols=[];meta=[]
    A.E.BP=A.bp(6,9)
    for depth,_,lam,pi,sig,pm,sm,n in sorted(specs):
        for si,s in enumerate(A.highest(lam,sig,6,9)):
            for pj,pol in enumerate(A.P.highest(lam,pi,pm)):
                choices=K.highest_pairs(pol,s,pi,sig,w,n)[0] if depth else [None]
                for ci,t in enumerate(choices):
                    block=K.paired_terms(t) if depth else A.P.paired(pol,s)
                    v,dv=A.E.evalblock(block,B.Y);v,dv,den=A.E.qtop(v,dv,B.Y,normalize='scale')
                    for short,actions in ((False,((3,2,1),(0,1,-1))),(True,((1,4,-1),(4,3,1)))):
                        raised=A.M.H(v,short)
                        for dst,src,sg in actions:
                            for a in range(4):
                                for k,x in dv[4*dst+a].items():A.M.add(raised,k,sg*B.Y[src][a]*x)
                        assert not raised
                    v=A.E.quotient(v)
                    if insert(piv,v):
                        cols.append(v);meta.append(dict(lam=lam,pi=pi,sig=sig,spin=si,poly=pj,cg=ci,depth=depth,den=den))
                        print('exact target',len(cols),flush=True)
                    if len(cols)==6:
                        rows=list(piv)
                        arr=[[F(v.get(k,0)) for v in cols] for k in rows]
                        out=dict(type=w,rows=rows,columns=meta,square=[[str(x) for x in r] for r in arr])
                        p=root/'seven-exact-target-8-1.json'
                        out=json.loads(json.dumps(out));p.write_text(json.dumps(out))
                        assert json.loads(p.read_text())==out
                        return
    raise ValueError('Insufficient target span')
if __name__=='__main__':run()
