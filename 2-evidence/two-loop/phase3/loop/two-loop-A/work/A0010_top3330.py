"""Full eight-column homogeneous 3330 row with the same angular
sewing and all-sector volume independently used for 3210. The known
h0 and h1 entries are absolute normalization controls."""
from A0010_matrix import *
from A0010_3210_transpose import specs,H,sign_flav
from A0010_3210_sectors import full as normal
from A0010_3210_transpose import unpack
import A0010_modcut as cut
from collections import Counter
from functools import cache
@cache
def top_rows():
    # All 24 high chiral generators are present before the inverse shear.
    # The full three-high and hard-negative orientation has positive sign.
    ns=[0]*3;pack=0;sg=1
    for f in range(4):
        a=specs(63,f);shape=[1]*4;shape[f]=len(a.T);arr=[v.reshape(shape) for v in a]
        pack=pack+(arr[0]<<(8*f));sg=sg*arr[1];ns=[x+y for x,y in zip(ns,arr[2:])]
    h=sum(ns);ret={}
    for j in range(4):
        if not j:q=h==0;coef=840*sg
        else:
            q=ns[j-1]==3
            for g in range(3):
                if g!=j-1:q=q&(ns[g]<=2)
            coef=-3*H[h]*sg
        ks=pack[q];cs=coef[q];ix=np.argsort(ks);un,at=np.unique(ks[ix],return_index=True);vs=np.add.reduceat(cs[ix],at)
        raw={int(k):int(v) for k,v in zip(un,vs) if v}
        if j:
            ret[j]=normal(raw,j,5)
        else:
            acc=[Counter() for _ in range(5)]
            for k,v in raw.items():
                ww=unpack(k);assert all((m&3)==1 for m in ww)
                w=sorted(t^3 for t in ww);b=w[0].bit_count()-2
                acc[b][sum(t<<(8*i) for i,t in enumerate(w))]+=v
            ret[0]={str(i):list(a.items()) for i,a in enumerate(acc)}
    return ret
@cache
def detectors(j,b):
    data=top_rows()[j-3][str(b)]
    if not data:return None
    terms=[];words=sorted({q for k,v in data for q in unpack(k)});ix={v:i for i,v in enumerate(words)}
    for k,v in data:
        q=sorted(unpack(k),key=lambda x:((x>>(2*(j-3)))&3)!=2)
        terms.append((tuple(ix[t] for t in q),v))
    l=sorted({q[:2] for q,v in terms});r=sorted({q[2:] for q,v in terms})
    li={q:i for i,q in enumerate(l)};ri={q:i for i,q in enumerate(r)}
    A=np.zeros((len(l),len(r)),np.int64)
    for q,v in terms:A[li[q[:2]],ri[q[2:]]]+=v
    return words,[np.array(l).T,np.array(r).T],A%P
def one(j,i,th,direct,fi=0):
    spin=4 if j==3 else 3;L,R,rf,pre,s=frame(j,i,spin,th,XI,FLAGS[fi],direct)
    arr=[np.zeros((F.N,n),np.int64) for n in (1,100,441)]
    for b in range(5):
        dt=detectors(j,b)
        if dt is None:continue
        w,pp,K=dt;X=minors_by_degree(j,i,rf,s,w,b);p=min(b,4-b)
        arr[p]=(arr[p]+pull_degree(X,pp,K))%P
    a4,M4=weight4();_,_,M6=operators()
    U=[arr[0][:,:,None],const_gemm(arr[1],M4.T)[:,a4],const_gemm(arr[2],M6.T)[:,mats]]
    U=[F.mul(x,F.const(pre).v)*pow(840,-1,P)%P for x in U]
    return allcols(L,R,[(F.shape_,U)])[0].tolist()
def run():
    from A0010_native import enable
    enable();cut.alpha={3:3,4:0,5:0,6:0};controls()
    fp=W/'A0010-3330-full.json';digest=sha256(b''.join((W/f).read_bytes() for f in files+['A0010_top3330.py','A0010_3210_normal.py','A0010_3210_sectors.py'])).hexdigest()
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(source=digest,prime=P,values={},summary={})
    assert z['source']==digest
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(z,separators=(',',':')));robust(tmp,fp)
    for j in (3,4,5,6):
        if str(j) in z['summary']:continue
        hits=[]
        for th in ([0,1,2] if j==3 else [1,2]):
            direct=shortlist(j,th,0);assert direct
            arr=[]
            for i in range(7):
                if i==j:continue
                key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    controls();z['values'][key]=one(j,i,th,direct);save()
                arr.append(z['values'][key])
            p0=0 if j==3 else 1;hits.append((np.array(arr).sum(0)%P*pow(th if p0 else 1,-1,P)%P).tolist())
        xs=[0,1,4] if j==3 else [1,4];v=coefficient(xs,hits,2 if j==3 else 0)
        z['summary'][str(j)]=v;save();print(j,v,flush=True)
    allv=np.sum(list(z['summary'].values()),axis=0)%P
    hard_norm=-6
    assert allv[1]==0 and allv[2]==(-1512*hard_norm)%P,(allv,hard_norm)
    z['full_normalized_homogeneous']=(allv[1:]*pow(hard_norm,-1,P)%P).tolist();save()
    return z['full_normalized_homogeneous']
if __name__=='__main__':print(json.dumps(run()))

