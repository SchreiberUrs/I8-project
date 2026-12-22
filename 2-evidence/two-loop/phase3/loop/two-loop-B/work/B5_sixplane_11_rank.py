"""Polynomial incoming images for the exterior-two detector on the chiral Grassmannian."""
from itertools import combinations,permutations
from pathlib import Path
import json,random,sys,time
import numpy as np
from B5_sixplane_11_sizes import ARCH
sys.path.insert(0,str(ARCH))
import seven_corner_terminal_rank as E
from B4_seven_label_bound import parity
p=1009; edges=E.edges; triples=list(combinations(range(7),3))
grp=E.group
tri=np.array([[triples.index(tuple(sorted(g[list(t)]))) for t in triples] for g in grp],dtype=np.int16).T
def fv(seed):
    rng=np.random.default_rng(seed)
    z=np.zeros((6,14),dtype=np.int64)
    for i in range(6):z[i,2*i]=1
    for _ in range(21):
        u=rng.integers(0,p,14)
        z=(z+np.outer(z@E.J@u%p,u))%p
    return z,rng
def data(seed,mode):
    z,rng=fv(seed);x,y=z[:,::2].T,z[:,1::2].T
    B=(x[:,:,None]*y[:,None,:]-y[:,:,None]*x[:,None,:])%p
    H=np.zeros((21,6,6),dtype=np.int64)
    a,b=np.array(edges).T
    for i,j in combinations(range(6),2):
        c,d,e,f=[k for k in range(6) if k not in (i,j)]
        raw=(B[a,c,d]*B[b,e,f]-B[a,c,e]*B[b,d,f]+B[a,c,f]*B[b,d,e]
             +B[b,c,d]*B[a,e,f]-B[b,c,e]*B[a,d,f]+B[b,c,f]*B[a,d,e])
        H[:,i,j]=((-1)**(i+j-1)*raw)%p;H[:,j,i]=-H[:,i,j]
    mass=H[:,4,5]%p
    vol=np.array([(H[edges.index((i,j))]*B[k]).sum()//2 for i,j,k in triples])%p
    P=B[:,:4,:4]
    if mode=='terminal':
        g=np.array([B[:,1,2],B[:,2,0],B[:,0,1]]).T
        direct=(g@B[:,:3,:3]@g.T%p).transpose(1,0,2)
        v=(B[:,:,:3]@g.T%p).transpose(0,2,1).reshape(49,6)
        mixed=v@H@v.T%p
        return mass,vol,direct.ravel(),mixed.ravel()
    dP=np.zeros_like(P)
    for i,j in combinations(range(4),2):
        c,d=[k for k in range(4) if k not in (i,j)]
        dP[:,i,j]=(-1)**(i+j)*P[:,c,d];dP[:,j,i]=-dP[:,i,j]
    mat=dP.transpose(1,0,2).reshape(4,28).copy()%p
    inds=[]
    for i in range(4):
        pos=np.flatnonzero(np.any(mat[i:]!=0,axis=0));j=next(int(h) for h in pos if h not in inds)
        k=i+int(np.flatnonzero(mat[i:,j])[0]);mat[[i,k]]=mat[[k,i]]
        mat[i]=mat[i]*pow(int(mat[i,j]),-1,p)%p
        for k in range(4):
            if k!=i:mat[k]=(mat[k]-mat[k,j]*mat[i])%p
        inds.append(j)
    v=rng.integers(0,p,28);v[inds]=0;v[inds]=-mat@v%p
    bvec=(dP@v.reshape(7,4,1))[:,:,0]%p
    assert not np.any(bvec.sum(axis=0)%p)
    u=rng.integers(0,p,4);d=dP@u%p
    direct=(bvec@P@d.T%p).transpose(1,0,2)
    direct=(direct+direct.transpose(2,1,0))%p
    vb=(B[:,:,:4]@bvec.T%p).transpose(0,2,1).reshape(49,6)
    vd=(B[:,:,:4]@d.T%p).transpose(0,2,1).reshape(49,6)
    mixed=vb@H@vd.T%p
    mixed=(mixed+mixed.transpose(0,2,1))%p
    return mass,vol,direct.ravel(),mixed.ravel(),bvec@u%p

def run(mode,goal,limit):
    path=Path(__file__).with_name('B5-11-'+mode+'-rank.json')
    res=json.loads(path.read_bytes()) if path.exists() else dict(mode=mode,columns=[],tried=0)
    if len(res['columns'])>=goal:return
    n=goal+8;fixtures=range(60321,60321+n)
    tables=[np.empty((s,n),dtype=np.int16) for s in ([21,35,343,21*49*49]+([7] if mode=='middle' else []))]
    for j,seed in enumerate(fixtures):
        for t,v in zip(tables,data(seed,mode)):t[:,j]=v
    rng=random.Random(175320+int(mode=='middle'))
    piv={};emap=E.emap
    def row(kind,params):
        if kind=='direct':
            a,i,c,j,es=params
            ix=(grp[:,i]*7+grp[:,c])*7+grp[:,j]
            v=tables[2][ix].astype(np.int32)*tables[1][tri[a]]%p
        elif kind=='mixed':
            a,c,i,d,j,es=params
            ix=(emap[a]*49+7*grp[:,c]+grp[:,i])*49+7*grp[:,d]+grp[:,j]
            v=tables[3][ix].astype(np.int32)
        else:
            a,i,es=params
            v=tables[4][grp[:,i]].astype(np.int32)*tables[1][tri[a]]%p
        for e in es:v=v*tables[0][emap[e]]%p
        return v.sum(axis=0)%p
    def add(r):
        for i,v in piv.items():
            if r[i]:r=(r-r[i]*v)%p
        nz=np.flatnonzero(r)
        if not len(nz):return None
        k=int(nz[0]);a=int(r[k]);piv[k]=r*pow(a,-1,p)%p
        return [k,a]
    for rec in res['columns']:
        assert add(row(rec['kind'],rec['input']))==rec['pivot']
    print(mode,'restored',len(piv),flush=True)
    for step in range(limit):
        kind=(['direct','mixed','h'] if mode=='middle' else ['direct','mixed'])[step%(3 if mode=='middle' else 2)]
        es=[rng.randrange(21) for _ in range(5 if kind=='h' else 4)]
        if kind=='direct':args=[rng.randrange(35),*rng.sample(range(7),3),es]
        elif kind=='mixed':args=[rng.randrange(21),*rng.sample(range(7),4),es]
        else:args=[rng.randrange(35),rng.randrange(7),es]
        if step<res['tried']:continue
        result=add(row(kind,args))
        if result:res['columns'].append(dict(kind=kind,input=args,pivot=result))
        if step%120==0 or step+1==limit or len(piv)==goal:
            res['tried']=step+1;path.write_text(json.dumps(res,separators=(',',':')))
            print(mode,step,len(piv),flush=True)
        if len(piv)==goal:break
if __name__=='__main__':
    kind=sys.argv[1];run(kind,222 if kind=='terminal' else 665,int(sys.argv[2]))

