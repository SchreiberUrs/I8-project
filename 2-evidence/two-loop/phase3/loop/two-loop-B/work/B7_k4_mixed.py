"""One shift on a minimal low slot, with the true first-admissible k=4 physical leg."""
import os,sys
os.environ.setdefault('I8_TATE_PRIME','1000003')
from B7_k4_module import raw,basis,R,sha256,json,np,cache,Path,fmpz_mat
from B5_soft_mixed_exact import Exact,slot,mapslot,size,P,centered,add,roots,W
from B5_soft_mixed_character import tens,inv
from B5_soft_top_pair_basis import Product
import B5_soft_mixed_shift as Mix
from collections import Counter
from types import SimpleNamespace
@cache
def phys(d):
    u=d-2;A,D,wt=raw(u);n=len(wt)
    C=basis(u) if u>=0 else np.zeros((n,0),np.int64)
    cols=[];left=[];ws=[]
    for w in sorted(set(map(tuple,wt))):
        rs=np.flatnonzero(np.all(wt==w,axis=1));js=np.flatnonzero(np.any(C[rs],axis=0));r=len(js)
        if len(rs)==r:continue
        if r:
            X=fmpz_mat(C[np.ix_(rs,js)].tolist());E,U=X.hnf(transform=True)
            assert all(not E[i,j] for i in range(r,E.nrows()) for j in range(r))
            V=np.array(U.inv().tolist(),np.int64);U=np.array(U.tolist(),np.int64)
        else:U=V=np.eye(len(rs),dtype=np.int64)
        m=len(rs)-r
        H=np.zeros((n,m),np.int64);L=np.zeros((m,n),np.int64)
        H[rs]=U[r:].T;L[:,rs]=V[:,r:].T
        cols.append(H);left.append(L);ws.extend([tuple(-x for x in w)]*m)
    H=np.column_stack(cols);L=np.vstack(left)
    assert np.array_equal(L@H,np.eye(H.shape[1],dtype=np.int64)) and not np.any(C.T@H)
    X=np.array([-L@f.T@H for f in A]);assert all(np.array_equal(H@g,-f.T@H) for g,f in zip(X,A))
    return SimpleNamespace(C=H,left=L,A=X%P,weights=np.array(ws))
@cache
def physdiff(d):
    h=phys(d);l=phys(d-1);D=raw(d-3)[1].transpose((0,2,1))
    g=[l.left@x@h.C for x in D]
    assert all(np.array_equal(l.C@y,x@h.C) for x,y in zip(D,g))
    return np.array(g)%P
Mix.mapslot=lambda k,d,q,g:physdiff(d) if k=='four' else mapslot(k,d,q,g)
class Model(Exact):
    def __init__(self,ks,dual):
        self.ks=ks;self.dual=dual;self.g=7;self.roots=(0,1,2)
        others=[10-2*size[k] for k in ks[1:3]]
        top=6+sum(others)+2;K=4+sum(size[k] for k in ks[1:])
        self.degree=top-(22-2*K//3)
        self.cap=(4,*(t-2 for t in others),2*size[ks[3]])
    def module(self,d,i):return phys(d[i]) if i==0 else slot(self.ks[i],d[i],i==3,7)
    @cache
    def H(self,d):
        def links(a,o):
            blocks=[self.link(d,a,o,i) for i in range(4)];l=blocks[0][1]
            ids=tuple(np.concatenate([u[2][j] for u in blocks]) for j in range(3))
            return l,ids
        ch=tens([Counter(map(tuple,self.module(d,i).weights)) for i in range(4)])
        obj=SimpleNamespace(keys=d,ids=lambda a:self.indices(d,a),rank_hw=lambda a:inv(ch),links=links)
        return Product.highest(obj,(0,0,0))
def run(key):
    names={'0':'zero','1':'small','2':'mid','3':'large','4':'four'};ks=tuple(names[c] for c in key)
    ranks=[]
    for dual,ops in [(False,[7]),(True,range(8))]:
        m=Model(ks,dual);n,G=m.measure(ops);ranks.append(G.rank())
        print(key,dual,'middle',n,'rank',ranks[-1],flush=True)
    h=n-sum(ranks);assert h>=0
    doc=dict(k=key,degree=m.degree,middle=n,outgoing=ranks[0],norm=ranks[1],H1=h,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),R/'B7_k4_module.py',R/'B7-k4-characters.json',R/'B5_soft_mixed_exact.py')})
    p=R/f'B7-k4-{key}.json';p.write_text(json.dumps(doc,indent=1)+'\n')
    print(key,'H1',h,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run(sys.argv[1])
