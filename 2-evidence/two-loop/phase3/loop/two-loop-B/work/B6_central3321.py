"""Exact mod-p halo on both 3321 physical tests, first two homogeneous sextic columns."""
from A0010_modfast import fast,frame,covariants,pull,minors,F,np,P
from A0010_rank_batch import DIRS,FLAGS,XI
from A0006_benchmark import controls
from pathlib import Path
from fractions import Fraction
from functools import cache
from time import process_time
from hashlib import sha256
import json,sys
import A0010_modcut as cut
W=Path(__file__).parent
K=(1,3,3,2)
DOC=json.loads((W/'B6-3321-coherent.json').read_bytes())
cut.alpha={3+j:3-k for j,k in enumerate(K)}
@cache
def detector(r,name):
    j=int(name[-1]);z=DOC[r]['channels'][name][2]
    den=DOC[r]['denominators'][name]
    terms=[(tuple(sorted(((int(k)>>(8*f))&255 for f in range(4)),key=lambda x:((x>>(2*j))&3)!=2)),v*pow(den,-1,P)%P) for k,v in z.items()]
    if not terms:return None
    words=sorted({x for q,v in terms for x in q});l=sorted({q[:2] for q,v in terms});rr=sorted({q[2:] for q,v in terms})
    li={q:i for i,q in enumerate(l)};ri={q:i for i,q in enumerate(rr)}
    A=np.zeros((len(l),len(rr)),np.int64)
    for q,v in terms:A[li[q[:2]],ri[q[2:]]]+=v
    return words,[[[words.index(a),words.index(b)] for a,b in pp] for pp in (l,rr)],A%P
def evaluate(j,i,th,flag):
    k=j-3;grav=('lowgrav' if not k else 'grav')+str(k)
    local=[(r,spin,detector(r,n)) for r in (0,1) for spin,n in [(3,'psi'+str(k)),(4,grav)]]
    for direc in DIRS:
        try:
            L,R,row,pref,s=frame(j,i,4,th,XI,flag,direc)
            states=[]
            for r,spin,d in local:
                if d is None:states.append(None);continue
                words,pp,A=d;X=minors(j,i,row,s,words)
                states.append(pull(X,pp,A))
            break
        except (ValueError,StopIteration):pass
    else:raise ValueError('degenerate angular root')
    H=fast(covariants(L,R));vals=[]
    for (_,spin,_),state in zip(local,states):
        if state is None:vals.append([0,0]);continue
        a=F.mul(F.mul(H,state[:,None,:]).sum(axis=-1)%P,F.const(pref).v)
        vals.append(a[F.coords.index((spin-2,*F.shape_[1:]))].tolist())
    return vals
def interp(xs,ys,k):
    z=np.zeros((2,2,2),np.int64)
    for i,x in enumerate(xs):
        a=[1];d=1
        for y in xs:
            if x==y:continue
            a=[v-y*w for v,w in zip([0]+a,a+[0])];d=d*(x-y)%P
        z=(z+np.array(ys[i])*int(a[k]*pow(d,-1,P)%P))%P
    return z
def run(fi,jobs):
    h=sha256(b''.join((W/k).read_bytes() for k in [Path(__file__).name,'B6-3321-coherent.json','A0010_modcut.py','A0010_modfast.py','A0010_modstate.py','A0010_modjet.py'])).hexdigest()
    p=W/f'B6-3321-central-{fi}.json'
    rec=json.loads(p.read_bytes()) if p.exists() else dict(prime=P,flag=FLAGS[fi],inputs=h,values={},summary={})
    assert rec['inputs']==h
    for j in jobs:
        xs=[];ys=[]
        for th in (0,1,2,3,4,5,6,7,-1,-2,-3,9,10,11):
            zz=[]
            for i in range(7):
                if i==j:continue
                label=f'{j}/{th}/{i}'
                if label not in rec['values']:
                    controls();now=process_time()
                    try:v=evaluate(j,i,th,FLAGS[fi])
                    except ValueError:v=None
                    rec['values'][label]=v;p.write_text(json.dumps(rec,separators=(',',':'))+'\n')
                    print(label,v,round(process_time()-now,2),flush=True)
                a=rec['values'][label]
                if a is None:break
                zz.append(a)
            if len(zz)==6:
                xs.append(th);ys.append((np.array(zz).sum(axis=0)%P).reshape(2,2,2).tolist())
            if len(xs)==5:break
        assert len(xs)==5,xs
        assert not np.any(interp(xs,ys,4)[:,0]),'noncubic gravitino after six emitters'
        v=interp(xs,ys,4-K[j-3])
        rec['summary'][str(j)]=v.tolist();p.write_text(json.dumps(rec,separators=(',',':'))+'\n')
        print('finished',j,v.tolist(),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),[int(i) for i in sys.argv[2:]] or range(3,7))

