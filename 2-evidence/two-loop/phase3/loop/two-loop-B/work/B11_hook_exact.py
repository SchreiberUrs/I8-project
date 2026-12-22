"""Rational split frame, exact 5040-term hook polarization and full exterior fibre evaluation."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations,product
from math import lcm,gcd
from pathlib import Path
import argparse,json,sys
import numpy as np
from B11_contacts import W,PROJ,CHI,frame,PM,PERM,es,closed_masks,exterior_indices,digest
from B11_fibre import add,act,word_vectors,pattern
from B11_rotation import sgn
sys.path.insert(0,str(PROJ/'work/order2-explicit/runtime-local'))
from flint import fmpq_mat,fmpz_mat,fmpq
def flatint(A):
    return [[int(A[i,j]) for j in range(A.ncols())] for i in range(A.nrows())]
def qt(A):
    return fmpq_mat([[str(x) for x in row] for row in A])
def append_basis(basis,v):
    a=dict(v)
    for i,u in sorted(basis.items()):
        c=a.get(i,0)
        if c:
            for j,d in u.items():add(a,j,-c*d)
    if not a:return False
    i=min(a);c=Q(a[i]);basis[i]={j:Q(d)/c for j,d in a.items()}
    return True
def spin_dual(v):
    out={}
    for m,val in v.items():
        a=[j for j in range(12) if m>>j&1];f=[(j+6)%12 for j in a];n=sum(1<<j for j in f);k=len(a)
        inv=sum(r>s for j,r in enumerate(f) for s in f[j+1:])
        c=(-1)**(sum(j>=6 for j in a)+inv+(12-k)*(11-k)//2)*sgn(4095^n,n)
        out[4095^n]=c*val
    return out
@cache
def spin():
    queue=[((),{23:1})];basis={};words=[];vec=[]
    for w,v in queue:
        if not append_basis(basis,v):continue
        words.append(w);vec.append(v)
        for j in range(6):queue.append((w+(j,),act(j,v)))
    assert len(words)==10
    dual=list(map(spin_dual,vec))
    G=qt([[sum(c*r.get(k,0) for k,c in v.items()) for r in dual] for v in vec]);assert G==G.transpose()
    return words,G.inv()
MASKS=[m for m in range(4096) if (m&1365).bit_count()==3 and (m&2730).bit_count()==1]
def wt(m):
    return tuple(((m>>(2*i))&3).bit_count()-((m>>(2*(i+3)))&3).bit_count() for i in range(3))
LABEL_ROOTS=(((1,0,1),(3,4,-1)),((2,1,1),(4,5,-1)),((5,2,1),))
def lower(v,j):
    out={}
    for m,c in v.items():
        for a,b,k in LABEL_ROOTS[j]:
            for s in (0,1):
                x,y=1<<(2*a+s),1<<(2*b+s)
                if m&y and not m&x:
                    n=m^y;add(out,n|x,c*k*sgn(y,n)*sgn(x,n))
    return out
@cache
def labels():
    queue=[{23:1}];piv={};selected=[]
    for v in queue:
        if not v:continue
        w=wt(next(iter(v)))
        if not append_basis(piv.setdefault(w,{}),v):continue
        selected.append(v)
        for j in range(3):queue.append(lower(v,j))
    assert len(selected)==70 and all(set(t)<=set(MASKS) for t in selected)
    ms=[m for m in MASKS if sum(wt(m))==0]
    zero=[v for v in selected if sum(wt(next(iter(v))))==0]
    U=qt([[v.get(k,0) for k in ms] for v in zero])
    adj=(U*U.transpose()).inv()*U
    return ms,zero,adj
def integral_exterior(rows):
    prev=np.zeros(1<<14,dtype=object);prev[0]=1
    for h,row in enumerate(rows,1):
        cols,masks,sub=exterior_indices(h)
        curr=np.zeros_like(prev);curr[masks]=((prev[sub]*row[cols])@np.array([(-1)**i for i in range(h-1,-1,-1)],dtype=object))
        prev=curr
    return prev
@cache
def permuted_node(seq):
    c=2*PM[:,[i//2 for i in seq]]+np.array([i%2 for i in seq])
    s=np.ones(len(PM),dtype=np.int64)
    for i,j in combinations(range(len(seq)),2):s*=np.sign(c[:,j]-c[:,i])
    return (1<<c).sum(axis=1),s
def terms(graph):
    nodes,e=graph;out=[]
    for bits in product((0,1),repeat=e):
        seqs=[[2*i+j for i in closed for j in (0,1)]+[2*i+(bits[a]^b) for a,b,i in slots] for closed,slots in nodes]
        if any(len(set(seq))!=len(seq) for seq in seqs):continue
        w=(-1)**sum(bits);ret=[]
        for seq in seqs:
            ix,sign=permuted_node(tuple(seq));w=w*sign;ret.append((len(seq),ix))
        out.append((w,ret))
    return out
def kinematic(seed,column):
    _,_,z=frame(seed,1009);zM=fmpz_mat(z.tolist());D=int(zM.det());assert D
    y=(fmpq_mat(zM).inv()*D).transpose();yy=[[int(y[i,j]) for j in range(7)] for i in range(7)]
    Z=np.zeros((14,14),dtype=object);Z[:7,::2]=z.astype(object);Z[7:,1::2]=np.asarray(yy,dtype=object)
    l=Z[[0,1,13,12]];lab=Z[[2,3,4,9,10,11]];mass=integral_exterior(l)[closed_masks(es)]
    emap=np.array([[es.index(tuple(sorted((pi[a],pi[b])))) for a,b in es] for pi in PM]);ma=mass[emap]
    data=json.loads((W/'B5-raw-six-211.json').read_bytes());idx=data['pivots'][column][1]
    x,i,y,j,seq,edges=data['patterns'][idx];gs=[data['templates'][x][i],data['templates'][y][j]]
    group=[terms(g) for g in gs]
    ms,zero,adj=labels();r4=integral_exterior(l)
    r5=[integral_exterior([*l,v]) for v in lab];r7={}
    vals=[[],[]]
    for mask in ms:
        a=tuple(h for h in range(6) if mask>>(2*h)&1);b=next(h for h in range(6) if mask>>(2*h+1)&1)
        if a not in r7:r7[a]=integral_exterior([*l,*[lab[h] for h in a]])
        tables={4:r4,5:r5[b],7:r7[a]}
        for k,ts in enumerate(group):
            value=np.zeros(len(PM),dtype=object)
            for sign,ix in ts:
                v=sign.astype(object)
                for h,q in ix:v=v*tables[h][q]
                value+=v
            vals[k].append(value)
    L,R=map(np.array,vals);R=R[:,PERM(seq)]
    weights=np.ones(len(PM),dtype=object)
    for e in edges:weights*=ma[:,e]
    V=fmpz_mat((L*weights[None,:]).tolist())*fmpz_mat(R.tolist()).transpose()
    V=V+V.transpose()
    # Each chiral covariant has two or more balanced physical four-row minors
    # and exactly two negatively charged residual rows. Each mass has two negative rows.
    power=sum(2*len(g[0])+2 for g in gs)+2*len(edges)
    assert power==16
    C=(adj*fmpq_mat(V)*adj.transpose())/D**power
    return C,dict(input_column=column,recipe_index=idx,seed=seed,frame_denominator=str(D),chiral_common_frame_power=power,
        all_zero_charge_slots=len(ms),zero_charge_irrep_dimension=len(zero),flavour_dimension=10)
def load_or_build(seed=89801,col=0):
    path=W/f'B11-hook-kinematic-{seed}-{col}.json'
    if path.is_file():
        d=json.loads(path.read_bytes());return qt(d['C']),d['metadata']
    C,metadata=kinematic(seed,col)
    path.write_text(json.dumps(dict(metadata=metadata,C=[[str(C[i,j]) for j in range(C.ncols())] for i in range(C.nrows())],
        inputs={s.name:digest(s) for s in (Path(__file__),W/'B11_fibre.py',W/'B5-raw-six-211.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    return C,metadata
class Hook:
    def __init__(self,seed=89801,col=0):
        self.C,self.metadata=load_or_build(seed,col)
        words,H=spin();_,zero,_=labels()
        cd=lcm(*(int(x.q) for x in self.C.entries()));hd=lcm(*(int(x.q) for x in H.entries()))
        self.den=64*cd*hd
        self.data=defaultdict(list)
        for i,vec in enumerate(zero):
            for f,v in enumerate(word_vectors(vec,words)):
                for m,c in v.items():self.data[m].append((i,f,int(c)))
        self.c=[[int(self.C[i,j]*cd) for j in range(self.C.ncols())] for i in range(self.C.nrows())]
        self.h=[[int(H[i,j]*hd) for j in range(H.ncols())] for i in range(H.nrows())]
    @cache
    def source(self,L,R):
        total=0
        for i,f,a in self.data.get(L,()):
            for j,g,b in self.data.get(R,()):
                h=self.h[f][g]
                if h:total+=a*b*h*self.c[i][j]
        return total
    @cache
    def value(self,m):
        L,R,z=pattern(m)
        return Q(sum(int(k)*self.source(int(i),int(j)) for i,j,k in zip(L,R,z)),self.den)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--seed',type=int,default=89801);ap.add_argument('--column',type=int,default=0)
    a=ap.parse_args();C,d=load_or_build(a.seed,a.column);print(d,C.nrows(),digest(W/f'B11-hook-kinematic-{a.seed}-{a.column}.json'),flush=True)
if __name__=='__main__':main()

