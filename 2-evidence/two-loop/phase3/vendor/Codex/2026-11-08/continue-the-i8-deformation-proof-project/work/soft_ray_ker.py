"""Full pure-parabolic coefficient CE for the soft opposite-ray spinor-kernel bundle."""
from itertools import combinations
from functools import cache
from collections import Counter,defaultdict
from pathlib import Path
import json,sys
from fractions import Fraction as F
from soft_hard_windows import ce,denom4,add,sub,symtype,sort
from rank1_soft_origin_eval import M,root
I=(0,1,2,4,8,3,5,9)
def weight(v):return tuple(1-2*((v>>a)&1) for a in range(4)) # doubled
def fw(s):return tuple(sum(((2*((s>>i)&1)-1)*weight(m)[j]) for i,m in enumerate(I))//2 for j in range(4))
def fw_raw(v):return tuple(sum(((2*((v>>i)&1)-1)*weight(m)[j]) for i,m in enumerate(I)) for j in range(4))
def csign(a):
    b=15^a;k=a.bit_count()
    return (-1)**(k*(k-1)//2+sum((b&((1<<i)-1)).bit_count() for i in range(4) if a>>i&1))
def ca(s,a):
    if a in I:q=M.bit(s,I.index(a),True);z=1
    else:q=M.bit(s,I.index(15^a),False);z=csign(a)
    return (q[0],q[1]*z) if q else None
def n1(m,a):
    t=M.bit(m,a,False)
    return (t[0],t[1]*(-1)**m.bit_count()) if t else None
def spin_action(m,i):
    if i<4:return n1(m,i)
    a,b=M.pairs[i-4];t=M.bit(m,b,False)
    if not t:return
    u=M.bit(t[0],a,False)
    if u:return (u[0],2*u[1]*t[1])
def words(i):
    terms=[]
    for m in range(16):
        t=spin_action(m,i)
        if t and t[0]<15^m:terms.append((t[0],15^m,t[1]*csign(m)))
    return terms
@cache
def action(s,i):
    v={}
    for a,b,c in words(i):
        t=ca(s,b)
        if t:
            u=ca(t[0],a)
            if u:M.add(v,u[0],u[1]*t[1]*c)
    return v
def check():
    for i in range(10):
        for m in range(16):
            n=spin_action(m,i)
            for s in range(256):
                out={};t=ca(s,m)
                if t:
                    for v,z in action(t[0],i).items():M.add(out,v,t[1]*z)
                for v,z in action(s,i).items():
                    t=ca(v,m)
                    if t:M.add(out,t[0],-z*t[1])
                if n:
                    t=ca(s,n[0])
                    if t:M.add(out,t[0],-t[1]*n[1])
                assert not out,(i,m,s,out)
def ce_w(cm):
    return tuple(-2*((cm>>k&1)+sum(int(k in p)*(cm>>(4+j)&1) for j,p in enumerate(M.pairs))) for k in range(4))
@cache
def d(key):
    cm,s=key;out={(k,s):z for k,z in M.ce_d(cm).items()}
    for i in range(10):
        u=M.wedge(1<<i,cm)
        if u:
            for k,z in action(s,i).items():M.add(out,(u[0],k),u[1]*z)
    return out
def rank(vs):
    piv={}
    for x in vs:
        v=dict(x)
        while v:
            k=min(v)
            if k not in piv:
                z=v[k]
                piv[k]={i:F(u,z) for i,u in v.items()}
                break
            z=v[k]
            for i,u in piv[k].items():M.add(v,i,-z*u)
    return len(piv)
def compute(parity):
    groups=defaultdict(list);raw=defaultdict(Counter);h=defaultdict(Counter)
    for s in range(256):
        if not s&1 or s.bit_count()%2!=parity:continue
        assert all(v%2==0 for v in fw_raw(s))
        for cm in range(1024):
            w=add(ce_w(cm),fw(s));q=cm.bit_count();groups[q,w].append((cm,s))
            assert sum(w)%2==0;raw[q,-sum(w)//2][w]+=1
    ranks={}
    for (q,w),keys in groups.items():
        for k in keys:
            dd={}
            for a,z in d(k).items():
                assert a[1]&1 and add(ce_w(a[0]),fw(a[1]))==w
                for b,u in d(a).items():M.add(dd,b,u*z)
            assert not dd
        ranks[q,w]=rank(d(k) for k in keys)
    for (q,w),v in groups.items():
        n=len(v)-ranks[q,w]-ranks.get((q-1,w),0)
        if n:h[q,-sum(w)//2][w]=n
    return raw,h
def inspect(raw,h,Wh):
    result=[]
    def mult(ch,w):
        return 0 if w is None else sum(s*ch[add(w,r)] for s,r in denom4)
    for t in (-1,0,1,2):
        pos=[];zero=[];pun=[]
        for (q,j),ch in raw.items():
            g=t-q;D=Wh-1+g;num=Wh+1+3*g+j-9
            if num%3:continue
            a=num//3
            if a>0:
                for p in (0,3):
                    ell=a+D-3-2*p;k=ell if p==0 else -ell-4
                    if k<0 or D-p<0:continue
                    z=mult(ch,symtype(j,k,bool(p)))
                    if z:pos.append((q,j,a,p,k,z))
            c=h[q,j]
            if a==0 and D>=0:
                for w in c:
                    if w!=tuple(sorted(w,reverse=True)) or D>7+(sum(w)-4*w[-1])//2:continue
                    z=mult(c,w)
                    if z:zero.append((q,j,D,w,z))
            for p in (0,3):
                ell=a+D-3-2*p;k=ell if p==0 else -ell-4
                if k<0 or D-p<0:continue
                z=mult(c,symtype(j,k,bool(p)))
                if z:pun.append((q,j,a-p,p,k,z))
        result.append(dict(t=t,positive=pos,zero=zero,punctured=pun))
    return result
if __name__=='__main__':
    check()
    print('40960 Clifford intertwining identities passed',flush=True)
    raw,h=compute(1)
    print('coefficient CE computed; all squares zero',flush=True)
    data=inspect(raw,h,17)
    print(data,flush=True)
    (root/'soft-ray-kernel-ce.json').write_text(json.dumps(data,indent=1))
