"""Replay the 262 chosen ordinary contacts at a second prime with a pairing recursion."""
from collections import defaultdict
from functools import cache
from itertools import combinations
from pathlib import Path
import hashlib
import json
import B9_contact_span as contact
import numpy as np
from flint import nmod_mat

W=Path(__file__).resolve().parent


def replay(p,receipt):
    contact.P=p
    tensor,prefactors,masses,n,normal,_,_=contact.setup()
    assert n==262
    families=defaultdict(list)
    for j,(a,edge) in enumerate(receipt['independent_recipes']):
        families[tuple(a)].append((j,contact.MASS.index(tuple(edge))))
    rows=receipt['independent_rows']
    table=np.empty((n,n),dtype=np.int64)
    for recipe,cols in families.items():
        # Each entry is the field-strength pair with the same distinguished momentum in both factors.
        v=np.zeros((len(prefactors),15,2,4*n),dtype=np.int64)
        for j,coef in enumerate(recipe):
            if coef:
                v+=coef*tensor[:,:,:,j,:].astype(np.int64)
        v%=p
        dots=(-(v[:,:,0,:]*v[:,:,1,:]%p)*normal)%p
        @cache
        def haf(labels):
            if not labels:
                return 1
            a=labels[0]
            out=0
            for i,b in enumerate(labels[1:],1):
                rest=labels[1:i]+labels[i+1:]
                out=(out+dots[:,contact.PAIRS.index((a,b)),:]*haf(rest))%p
            return out
        pairings=haf(tuple(range(6)))
        t=(pairings*prefactors%p).reshape(-1,n,4).sum(axis=2)%p
        for j,edge in cols:
            table[:,j]=(t.T@masses[:,edge]%p)[rows]
    m=nmod_mat(table.tolist(),p)
    d=int(m.det())
    assert d!=0
    if p==receipt['p']:
        assert d==receipt['determinant']
    return dict(determinant=d,minor_size=n,matrix_sha256=hashlib.sha256(table.astype('<u4').tobytes()).hexdigest())


def main():
    ptr=W/'B9-contact-span.json'
    r=json.loads(ptr.read_bytes())
    results={}
    for p in (1009,65537):
        results[p]=replay(p,r)
        print(p,results[p],flush=True)
    dest=W/'B9-contact-minor-recheck.json'
    dest.write_text(json.dumps(dict(results=results,inputs={s.name:hashlib.sha256(s.read_bytes()).hexdigest()
           for s in (Path(__file__),ptr,W/'B9_contact_span.py')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True)


if __name__=='__main__':
    main()
