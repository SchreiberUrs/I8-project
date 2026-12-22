"""Realize the highest residual O(4) (2,2) component inside the single chiral shape (6,4,2,2)."""
from gale_cubic_labels import *
from itertools import permutations
from fractions import Fraction
from flint import fmpq_mat
def run(save):
    zero=(0,)*8
    def mon(*ids):
        g=[0]*8
        for i in ids:g[i]+=1
        return tuple(g)
    def mul(x,y):
        q=Counter()
        for a,z in x.items():
            for b,t in y.items():q[tuple(c+d for c,d in zip(a,b))]+=z*t
        return q
    def op(f,i):
        q=Counter()
        for a,z in f.items():
            for j in (i,i+4):
                if a[j]:
                    b=list(a);b[j]-=1;b[j+1]+=1;q[tuple(b)]+=z*a[j]
        return q
    bracket=Counter({mon(0,5):1,mon(1,4):-1});sq=mul(bracket,bracket);h=mul(sq,{mon(0,0):1})
    rows=[]
    for delta,target in (((0,1,2),mon(0,3)),((0,0,1),mon(1,2))):
        g=mul(sq,{target:1});words=sorted(set(permutations(delta)));allc=[]
        for w in words:
            v=h
            for i in w:v=op(v,i)
            allc.append(v)
        ex=sorted(set(g)|set().union(*[set(v) for v in allc]));M=fmpq_mat([[v[t] for v in allc]+[g[t]] for t in ex]);R,r=M.rref();sol=[Fraction(0)]*len(words)
        for i in range(r):
            j=next(j for j in range(len(words)+1) if R[i,j]);assert j<len(words);sol[j]=Fraction(str(R[i,len(words)]))
        assert all(sum(x*v[t] for x,v in zip(sol,allc))==g[t] for t in ex)
        rows.extend([[w,c.numerator,c.denominator] for w,c in zip(words,sol) if c])
    src=ROOT/'gale-cubic-labels.json';w=next(v for v in json.loads(src.read_bytes())['rows'] if v['n']==8)
    assert w['mu']==[6,4,2,2] and all(not t[2] for t in w['evaluations']) and any(t[3] for t in w['evaluations'])
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src)},words=rows)
    if save:(ROOT/'eight-cubic-label-word.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
    print(rows,flush=True)
if __name__=='__main__':run('--save' in sys.argv)
