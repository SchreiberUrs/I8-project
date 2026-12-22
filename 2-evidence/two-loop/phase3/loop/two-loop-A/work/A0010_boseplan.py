"""Bose-orbit representation of every sextic polynomial contact with the
five residual sectors paired by symplectic conjugacy. Include the GX
polynomial column separately from its rational exchanges."""
from A0010_thin import *
from itertools import permutations
from collections import Counter
def encode(w):
    v=0
    for a in w:v=6*v+a
    return v
def atom(k,w):
    if k=='s' or k=='T':w=sorted(w)
    elif k=='C':w=sorted(w[:2])+sorted(w[2:])
    elif k=='D':w=sorted(w[:2])+[min(w[2],w[4]),w[3],max(w[2],w[4])]
    elif k=='E':
        a,b=sorted([sorted(w[1:3]),sorted(w[3:])]);w=[w[0],*a,*b]
    return (k,encode(w))
@cache
def plan():
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    ker=[[Rat(x) for x in a] for a in json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    cols=[list(V.V.inputs()[0])]+ker;tabs=V.J.tables();st=np.cumsum([0]+list(map(len,tabs)))
    ret=[];atoms=defaultdict(set)
    for b in range(3):
        for idx,(degree,w) in enumerate(tabs[b]):
            cc=tuple(F.red(-(c[st[b]+idx]+c[st[4-b]+idx])/Rat(2)) for c in cols)
            if not any(cc):continue
            terms=Counter()
            for p in permutations(range(6)):
                xs=[];ss=[];sign=1
                for k,ids in w:
                    item=atom(k,[p[i] for i in ids]);atoms[k].add(item[1])
                    if k=='s':ss.append(item[1])
                    else:xs.append(item)
                if b==2:
                    xs+= [('tau',0)]*(4-degree);xs.sort()
                if b:
                    u,v=xs[:2],xs[2:]
                    if b==1:
                        if u[0]==u[1] or v[0]==v[1]:continue
                        sign=(-1)**(int(u[0]>u[1])+int(v[0]>v[1]))
                    ab=sorted((tuple(sorted(u)),tuple(sorted(v))))
                else:ab=((),())
                ss.sort();cut=len(ss)//2
                A=(tuple(ss[:cut]),ab[0]);B=(tuple(ss[cut:]),ab[1])
                if A>B:A,B=B,A
                terms[A,B]+=sign
            terms={q:c for q,c in terms.items() if c}
            if terms:ret.append((b,idx,cc,terms))
    return {k:sorted(v) for k,v in atoms.items()},ret
if __name__=='__main__':
    atoms,rs=plan();print(json.dumps(dict(atoms={k:len(v) for k,v in atoms.items()},
        entries=[sum(len(r) for b,i,c,r in rs if b==k) for k in range(3)],
        factors=[len({a for b,i,c,r in rs if b==k for pp in r for a in pp}) for k in range(3)])))

