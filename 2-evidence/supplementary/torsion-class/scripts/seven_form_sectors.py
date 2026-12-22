"""Resolve the 45 -> 144 -> 415 count into physical-jet monomial sectors."""
import spinorial_counts as b
from collections import Counter
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
G={}
for j in range(3):
    G['F'+str(j)]=b.highest((j,0,0,1,0)),False
    G['r'+str(j)]=b.highest((j,1,0,0,1)),True
    G['W'+str(j)]=b.highest((j,2,0,0,0)),False

def power(g,odd,n):
    h=[{b.ZERO:1}]
    for k in range(1,n+1):
        c=Counter()
        for m in range(1,k+1):
            for l,a in h[k-m].items():
                for r,d in b.times_adams(l,g,m).items():c[r]+=(-1 if odd and m%2==0 else 1)*a*d
        assert all(v%k==0 and v>=0 for v in c.values())
        h.append({r:v//k for r,v in c.items() if v})
    return h[n]

def sector(names,q):
    out={b.ZERO:1}
    for name,n in Counter(names).items():
        g,odd=G[name];fac=power(g,odd,n);nxt=Counter()
        for l,a in out.items():
            for r,c in fac.items():
                # Multiply by the irrep with the smaller number of weights.
                left,right=(l,r) if b.dim(r)<b.dim(l) else (r,l)
                for k,d in b.times_adams(left,right,1).items():nxt[k]+=a*c*d
        out=dict(nxt)
    targets=[b.highest((1,j,0,0,q-2-2*j)) for j in range((q-2)//2+1)]
    return [out.get(r,0) for r in targets]

def main():
    sectors={5:[['F0','r1'],['F1','r0'],['W0','r0'],['F0','F0','r0']],
      6:[['F0','F2'],['F1','F1'],['F0','W1'],['F1','W0'],['W0','W0'],['r0','r1'],
         ['F0','F0','W0'],['F0','F0','F1'],['F0','r0','r0'],['F0']*4],
      7:[['F0','r2'],['F1','r1'],['F2','r0'],['W0','r1'],['W1','r0'],
         ['F0','F0','r1'],['F0','F1','r0'],['F0','W0','r0'],['r0']*3,['F0']*3+['r0']]}
    result=[]
    for q,rows in sectors.items():
        total=0
        for names in rows:
            split=sector(names,q);total+=sum(split)
            r={'q':q,'sector':names,'split':split,'dimension':sum(split)};result.append(r);print(r,flush=True)
        assert total=={5:45,6:144,7:415}[q],(q,total)
    (ROOT/'certificates/seven-form-sectors.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
