"""Exact row-span certificate for Taylor restrictions of one-origin hook sections."""
from B6_one_origin_corners import W,json,np,sha256,det
from B5_soft_hook_sections import Hook
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat
from itertools import combinations
from math import gcd
from functools import reduce
import sys
P=1009

def primitive(x):
    d=reduce(gcd,map(int,x),0)
    return [int(h)//abs(d) for h in x] if d else [0]*len(x)
def raw_int(f,z):
    # Each column is permuted with the orientation of its determinant.
    tab=[]
    for n,sets,ix,sg in [(2,f.two,f.i2,f.s2),(3,f.three,f.i3,f.s3),(4,f.four,f.i4,f.s4)]:
        v=np.array([det(z[:n,list(q)]) for q in sets],np.int64)
        tab.append(v[ix]*sg)
    return tab
def sample(f,ws,seed):
    rng=np.random.default_rng(827311+seed);z=np.zeros((4,6),np.int64);n=1+seed%2
    z[:,:4]=rng.integers(-n,n+1,(4,4));z[:,4]=-z[:,:4].sum(axis=1)
    h=rng.integers(-2,3,4);vel=np.zeros_like(z);vel[:,5]=h;vel[:,4]=-h
    zz=raw_int(f,z);yy=[b-a for a,b in zip(zz,raw_int(f,z+vel))]
    pair,tri,quad=np.array([u for u,v,w in ws]),np.array([v for u,v,w in ws]),np.array([w for u,v,w in ws])
    co=np.zeros((3,len(ws),720),np.int64);co[0]=f.sg
    for s,idx in [(2,quad),(1,tri),*[(0,pair[:,j]) for j in range(7)]]:
        x=zz[s][idx];y=yy[s][idx]
        if co.dtype!=object:
            bound=int(np.max(np.abs(co)))*(int(np.max(np.abs(x)))+int(np.max(np.abs(y))))
            if bound>=2**61:co=co.astype(object)
        r=co[2]*x+co[1]*y;q=co[1]*x+co[0]*y;co[0]*=x;co[1]=q;co[2]=r
    if co.dtype!=object and int(np.max(np.abs(co)))*720>=2**62:co=co.astype(object)
    return [primitive(v) for v in co.sum(axis=2).tolist()]

def run():
    src=W/'B5-one-soft-hook.json';ws=json.loads(src.read_bytes())['words'];f=Hook(6)
    path=W/'B6-one-origin-exact-orders.json'
    source=[src,W/'B6-one-origin-corners-all-0.json',W/'B6_one_origin_exact_orders.py']
    hs={p.name:sha256(p.read_bytes()).hexdigest() for p in source}
    state=json.loads(path.read_bytes()) if path.exists() else dict(inputs=hs,rows=[],pivots=[],next_seed=0)
    assert state['inputs']==hs
    piv={};selected=state['rows']
    def add(row):
        v=np.array([x%P for x in row],np.int64)
        for i,y in piv.items():
            if v[i]:v=(v-v[i]*y)%P
        a=np.flatnonzero(v)
        if len(a):
            i=int(a[0]);piv[i]=v*pow(int(v[i]),-1,P)%P;return True
        return False
    for row in selected:assert add(row)
    from B6_io import save
    for s in range(state['next_seed'],300):
        if len(selected)>=89:break
        for k,q in enumerate(sample(f,ws,s)):
            if add(q):selected.append(q);state['pivots'].append((s,k))
        state['next_seed']=s+1
        if s%12==11:save(path,state);print(s+1,len(selected),flush=True)
    save(path,state);assert len(selected)==89,len(selected)
    b=[primitive(v) for v in json.loads(source[1].read_bytes())['rows'].values()]
    mat=fmpz_mat(selected);assert mat.rank()==89
    # Give an independently checkable integer matrix identity: every allowed
    # section lies in the right nullspace of the displayed necessary rows.
    ker,num=mat.nullspace();assert num==7
    ks=[primitive([ker[i,j] for i in range(96)]) for j in range(num)]
    V=fmpz_mat(ks).transpose();assert not any(mat*V) and V.rank()==7
    evaluations=fmpz_mat(b)*V
    state['kernel']=ks;state['on_kernel']=evaluations.tolist()
    state['on_kernel']=[[str(x) for x in row] for row in state['on_kernel']]
    state['corner_ranks']=[fmpz_mat(b[:n]).__mul__(V).rank() for n in (1,5,6)]
    state['kernel_rank']=num;save(path,state);print('ranks',state['corner_ranks'],flush=True)
if __name__=='__main__':run()

