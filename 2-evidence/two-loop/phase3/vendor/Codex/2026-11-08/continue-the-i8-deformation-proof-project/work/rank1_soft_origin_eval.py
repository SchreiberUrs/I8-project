"""Hard m=3: exact tau-zero polynomial evaluations by Hartogs on the 4-by-3 Stiefel open orbit."""
from pathlib import Path
import sys,itertools,json
from functools import lru_cache
from collections import Counter
import numpy as np
root=Path(__file__).resolve().parent
base=Path(r'<private-archive>/Codex/i8u4/project/work/continuation-until-notice-2026-11-04')
sys.path.insert(0,str(base))
import internal_rank_one_m5_model as M
from internal_rank_one_m4_hook_pilot import spinA as split_spinA
P=1009
def chi(s,f,a,b):
    if a==b:return None
    sg=1 if a<b else -1
    p=tuple(sorted((a,b)));q=tuple(i for i in range(4) if i not in p)
    if f==0:j=M.pairs.index(p);create=True
    elif f==1:j=M.pairs.index(q);create=False;sg*=M.eps(p+q)
    elif 0 in p:j=6+p[1]-1;create=True
    else:j=6+q[1]-1;create=False;sg*=M.eps((0,q[1])+p)
    t=M.bit(s,j,create)
    return (t[0],t[1]*sg) if t else None
def charge(v,a):
    out={}
    for s,x in v.items():
        for f in range(3):
            t=chi(s,f,a,f)
            if t:M.add(out,t[0],t[1]*x)
    return out
@lru_cache(None)
def spinA(s,a,b):
    mask=(s&63)|((s>>6)<<12)
    # m4 pilot changes the imported m5 spin generator at import; restore original odd action explicitly.
    o=split_spinA(s&63,a,b);out={k|(s&~63):v for k,v in o.items()}
    z=s>>6;tab=M.odd if z.bit_count()%2 else M.even
    ix,sg=tab[z];src,dst,c=(b,a,1) if tab is M.odd else (a,b,-1)
    if ix==src:
        zz,sg2=next((x,lock) for x,(i,lock) in tab.items() if i==dst)
        M.add(out,(s&63)|(zz<<6),c*sg*sg2)
    return out
def diag_odd(s):
    z=s>>6;tab=M.odd if z.bit_count()%2 else M.even
    i,_=tab[z];return (1 if tab is M.odd else -1)*(1 if i<3 else -3)
def scalarweight(s):
    return sum(2 if 3 not in ij else -2 for j,ij in enumerate(M.pairs) if s>>j&1)+diag_odd(s)
def weight_ce(cm):
    return -sum((1 if a<3 else -3) for a in range(4) if cm>>a&1)-sum(sum(1 if a<3 else -3 for a in p) for k,p in enumerate(M.pairs) if cm>>(k+4)&1)
def weight_ext(mask):return sum(1 if a<3 else -3 for a in range(4) if mask>>a&1)
@lru_cache(None)
def cebasis(q,j):
    cms=[s for s in range(1024) if s.bit_count()==q and (s&15).bit_count()+2*(s>>4).bit_count()==j]
    adj={}
    for s in range(1024):
        if s.bit_count()!=q-1:continue
        for k,z in M.ce_d(s).items():
            if k in cms:adj.setdefault(k,{})[s]=z
    cols=[{**{(0,k):v for k,v in M.ce_d(s).items()},**{(1,k):v for k,v in adj.get(s,{}).items()}} for s in cms]
    return [{cms[i]:z for i,z in v.items()} for v in M.kernel(cols)]
@lru_cache(None)
def ker_spin():
    vs=[]
    for s in range(512):
        v={s:1}
        for a in range(4):v=charge(v,a)
        if v:vs.append(v)
    S=M.rankbasis(vs);assert len(S)==32
    assert all(len({scalarweight(i) for i in v})==1 for v in S)
    return S
@lru_cache(None)
def basis(q,j,D,r):
    S=ker_spin();C=cebasis(q,j);X=[i for i in range(16) if i.bit_count()==r]
    pre=[];cols=[]
    for i,v in enumerate(S):
        for k,c in enumerate(C):
            assert len({weight_ce(cm) for cm in c})==1
            for x in X:
                if scalarweight(next(iter(v)))+weight_ce(next(iter(c)))+weight_ext(x)!=D:continue
                entry={(s,cm,x):u*t for s,u in v.items() for cm,t in c.items()}
                pre.append(entry);col={}
                for a in range(3):
                    for (s,cm,ex),z in entry.items():
                        for ss,u in spinA(s,a,3).items():M.add(col,(a,ss,cm,ex),u*z)
                        for cc,u in M.ceA_mask(cm,a,3).items():M.add(col,(a,s,cc,ex),u*z)
                        tt=M.move(ex,a,3)
                        if tt:M.add(col,(a,s,cm,tt[0]),tt[1]*z)
                cols.append(col)
    vals=[]
    for comb in M.kernel(cols):
        v={}
        for i,z in comb.items():
            for k,x in pre[i].items():M.add(v,k,z*x)
        vals.append(v)
    return vals,len(pre)
if __name__=='__main__':
    ledger=json.loads((root/'rank1_soft_origin_window.json').read_text())
    for row in ledger:
        print('e z',row['e'],row['z'],flush=True)
        row['evaluations']=[]
        for t,q,j,g,D,_ in row['zero']:
            v,n=basis(q,j,D,row['r'])
            print(t,q,j,D,'potential',n,'global',len(v),flush=True)
            row['evaluations'].append(dict(t=t,q=q,j=j,D=D,raw=n,dimension=len(v)))
    (root/'rank1_soft_origin_eval.json').write_text(json.dumps(ledger,indent=1))
