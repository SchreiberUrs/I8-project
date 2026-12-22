"""High-even 3321 duals with the *raised middle slot* shifted, on both first velocity channels."""
from B5_soft_harden_mid_exact import Exact,size,extra,mod,check_legs,centered,add,W,np,fmpz_mat,bounded
from B6_split_to_unit import embedding,mapped,sgn
from B5_soft_clifford_modules import masks
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from functools import cache
from math import gcd,lcm
from pathlib import Path
from hashlib import sha256
import json
ROOT=Path(__file__).resolve().parent
def gram(blocks,n):
    G=fmpz_mat(n,n)
    for x in blocks:
        z=fmpz_mat(x.tolist());G+=z.transpose()*z
    return G
def null(G):
    U,n=G.nullspace();v=[]
    for j in range(n):
        x=[int(U[i,j]) for i in range(U.nrows())];g=gcd(*x);v.append([u//g for u in x])
    return np.array(v,np.int64).T
def space(ks,dual,sequence):
    m=Exact(ks,7,dual);n,table=m.start();orig=m.degree;print('obtained scalar space',ks,n,orig,flush=True)
    even={d:x.copy() for d,x in table.items()};zero=(0,0,0)
    for d,x in table.items():
        e=(d[1],d[0],*d[2:]);u,_=m.indices(d,zero);_,ix=m.indices(e,zero)
        ix0=[ix[(j,i,k,l)] for i,j,k,l in u];even[e][ix0]+=(-1)**(d[0]*d[1])*x
    G=gram(even.values(),n);r,den,rk=G.rref();piv=[next(j for j in range(n) if r[i,j]) for i in range(rk)]
    table={d:x[:,piv] for d,x in even.items()};U=table;a=zero
    for o in sequence:U=m.apply(a,U,o);a=add(a,W[o])
    cycle=null(gram(U.values(),len(piv)));print('high even',dual,len(piv),cycle.shape,flush=True)
    return m,{d:x@cycle for d,x in table.items()}
def projected(old,src,new,tar):
    count_a=next(iter(src.values())).shape[1];count_b=next(iter(tar.values())).shape[1]
    B=fmpz_mat(count_b,count_a)
    for d,x in src.items():
        y=tar[d];o=mod('mid',d[3]);n=mod('extra',d[3]);F=centered(o.extract(n.C[-len(o.C):])).T
        assert np.array_equal(o.C@F.T,n.C[-len(o.C):])
        u,_=old.indices(d,(0,0,0));v,ix=new.indices(d,(0,0,0))
        s=np.zeros((len(v),count_a),np.int64)
        for j in np.unique(u[:,-1]):
            cs=np.flatnonzero(u[:,-1]==j)
            for k in np.flatnonzero(F[:,j]):
                ds=[ix[(i0,i1,i2,k)] for i0,i1,i2 in u[cs,:3]];s[ds]+=F[k,j]*x[cs]
        B+=fmpz_mat(y.tolist()).transpose()*fmpz_mat(s.tolist())
    return B
def expand(terms):
    out=[defaultdict(Q),defaultdict(Q)]
    for d,coords,vals in terms:
        hi=[embedding(k,n,False)[j] for k,n,j in zip(('large','large','small'),d[:3],coords[:3])]
        C=mod('extra',d[3]).C[:,coords[3]];v=[];h=2-d[3];small=masks(8,h);big=masks(8,h+2)
        assert len(C)==7*len(small)+len(big)
        for i,c in enumerate(C):
            if not c:continue
            if i<7*len(small):b=i//len(small);word=small[i%len(small)]
            else:b=-1;word=big[i-7*len(small)]
            word,s=mapped(word);v.append((b,word,s*int(c)))
        for (j,x),(k,y),(m,z),(b,l,vv) in product(*hi,v):
            sign=(-1)**(sum(d[:3])*l.bit_count());word=l+(j<<8)+(k<<16)+(m<<24)
            for r,w in zip(out,vals):
                if w:r[b,word]+=x*y*z*vv*w*sign
    res=[]
    for r in out:
        den=lcm(*(v.denominator for v in r.values()));raw={k:int(v*den) for k,v in r.items() if v};g=gcd(*raw.values())
        res.append(dict(y=[[k,v//g] for (j,k),v in sorted(raw.items()) if j<0],z=[[j,k,v//g] for (j,k),v in sorted(raw.items()) if j>=0],raw_scale=str(Q(den,g))))
    return res
def run():
    extra();old=('large','large','small','mid');new=old[:-1]+('extra',)
    check_legs(Exact(old,7));m,X=space(old,False,[7]);t,Y=space(new,True,range(8));B=projected(m,X,t,Y)
    assert B.rank()==2
    cols=[]
    for i in sorted(range(B.nrows()),key=lambda j:sum(np.count_nonzero(a[:,j]) for a in Y.values())):
        if fmpz_mat([B.tolist()[j] for j in cols+[i]]).rank()>len(cols):cols.append(i)
    assert len(cols)==2;terms=[]
    for d,y in Y.items():
        ids,_=t.indices(d,(0,0,0));selected=y[:,cols]
        for key,row in zip(ids,selected):
            if np.any(row):terms.append([d,key.tolist(),row.tolist()])
    rows=expand(terms)
    paths=[Path(__file__),ROOT/'B5_soft_harden_mid_exact.py',ROOT/'B5_soft_mixed_exact.py',ROOT/'B5_soft_clifford_modules.py',ROOT/'B6_split_to_unit.py']
    doc=dict(slot_order='raised k2, high k3, high k3, high k1 in the B6 unit spin frame',label='3321, high-even',terms=terms,rows=rows,
        minimal_cycle_pairing=[[str(x) for x in B.tolist()[j]] for j in cols],inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in paths})
    dest=ROOT/'B7-middle-velocity.json';dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('rows',[(len(v['y']),len(v['z'])) for v in rows],sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
