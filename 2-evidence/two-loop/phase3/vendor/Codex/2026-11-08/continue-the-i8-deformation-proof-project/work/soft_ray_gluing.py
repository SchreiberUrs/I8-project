"""Verify the punctured comparison for the opposite-ray Clifford kernel by its linear resolution."""
from pathlib import Path
from soft_hard_windows import kostant, symtype
from fractions import Fraction
import json
import numpy as np

root=Path(__file__).resolve().parent
even=((2,2,2,0),(4,0,0,0))
odd=((3,1,1,1),)

def punct(lam,W,t):
    hits=[]
    for q,w in kostant(lam):
        j=-sum(w)//2
        for p in (0,3):
            g=t-q-p
            D=W-1+g
            n=W-8+3*g+j
            if n%3 or D<0:continue
            a=n//3
            ell=a+D-3
            k=ell if not p else -ell-4
            if k>=0 and symtype(j,k,bool(p))==w:
                hits.append((q,p,g,D,a,k))
    return hits

def minor(file):
    data=json.loads((root/file).read_text())
    matrix=[[Fraction(v) for v in col] for col in data['columns']]
    assert all(x.denominator==1 for col in matrix for x in col)
    def replay(p,chosen):
        a=np.array([[int(x)%p for x in matrix[i]] for i in chosen],dtype=np.int64).T.copy()
        piv=[];det=1
        for i in range(a.shape[1]):
            j=len(piv)
            candidates=np.flatnonzero(a[j:,i])
            if not len(candidates):continue
            k=j+int(candidates[0])
            if k!=j:
                a[[j,k]]=a[[k,j]]
                det=-det
            z=int(a[j,i])
            det=det*z%p
            a[j+1:,i:]=(a[j+1:,i:]-(a[j+1:,i]*pow(z,-1,p)%p)[:,None]*a[j,i:])%p
            piv.append(chosen[i])
            if len(piv)==len(a):break
        return piv,det%p
    cols,z=replay(1009,list(range(len(matrix))))
    other,y=replay(1013,cols)
    assert len(cols)==data['target'] and other==cols
    return dict(q=data['q'],source=data['source'],target=data['target'],columns=cols,residues=[z,y])

if __name__=='__main__':
    hits=[(r,lam,x) for r in range(49) for lam in (odd if r%2 else even)
          for x in punct(lam,18+r,-1)]
    print('punctured constant resolution diagonal',hits,flush=True)
    assert not hits
    # Terminal kernel at Wh=66 or larger, shell comparison t in [-3,2].
    # Four nil one-form and six nil two-form weights have spread <=4 and |central|<=16.
    # Either half-spin of Spin16 restricts inside F+R+Psi, spread <=4 and |central|<=4.
    # Conservatively allow 10 further units of central weight.
    lowest=(4*66-8-26)//3-4-2*16
    assert lowest>8
    ms=[minor(f'soft-ray-hook-{q}.json') for q in (6,7)]
    print('minors',[(m['source'],m['target'],m['residues']) for m in ms],flush=True)
    (root/'soft-ray-gluing-control.json').write_text(json.dumps(dict(resolution_tested=49,terminal_ell_lower=lowest,minors=ms),indent=1))
