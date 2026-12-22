"""Checkpointed modular lower-image tests for a single longitudinal flag.
Each root is an exact finite-field computation and is used only for rank.
A stored result is tied to the hash of all local arithmetic scripts.
"""
from A0010_modstate import *
from A0006_benchmark import controls
from hashlib import sha256
from time import process_time
import sys
W=Path(__file__).resolve().parent
INPUTS=['A0010_rank_batch.py','A0010_modstate.py','A0010_modcut.py','A0010_modjet.py','A0010-3210-normal.json']
FLAGS=[
 [[1,3],[2,-3],[3,1],[-1,2]],
 [[-1,3],[1,2],[4,-1],[2,3]],
 [[3,2],[1,-3],[2,5],[3,-1]],
 [[2,-3],[-3,-1],[-1,4],[3,2]]]
XI=[0,2,-1,3]
DIRS=[(2,3,-1,4),(-3,1,5,2),(4,1,2,7),(5,-2,1,6),(-1,3,-4,1)]
def both(j,i,theta,rs):
    for direct in DIRS:
        try:
            L,R,rf,pre,s=frame(j,i,4,theta,XI,rs,direct)
            rec=[]
            for spin,n in ((3,'psi'),(4,'grav')):
                words,pp,K=detector(n+str(j-3));X=minors(j,i,rf,s,words)
                W0=pull(X,pp,K)
                rec.append((F.coords.index((spin-2,*F.shape_[1:])),W0))
            break
        except (ValueError,StopIteration):pass
    else:raise ValueError('no moving-root chart')
    H=actual(covariants(L,R))
    vals=[]
    for idx,W0 in rec:
        val=F.mul(F.mul(H,W0[:,None,:]).sum(axis=-1)%P,F.const(pre).v)
        vals.append((val[idx]*pow(840,-1,P)%P).tolist())
    return vals
def comp(labs,ys,k):
    # Coefficient of X^k by Lagrange interpolation in F_p.
    out=np.zeros(2,dtype=np.int64)
    for q,x in enumerate(labs):
        a=[1];d=1
        for y in labs:
            if y==x:continue
            b=[0]*(len(a)+1)
            for i,v in enumerate(a):b[i]-=v*y;b[i+1]+=v
            a=b;d=d*(x-y)%P
        out=(out+np.array(ys[q])*int(a[k]*pow(d,-1,P)%P))%P
    return out.tolist()
def main(n,jobs):
    controls();fp=W/f'A0010-3210-rank-flag{n}.json';h=sha256(b''.join((W/p).read_bytes() for p in INPUTS)).hexdigest()
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(prime=P,source_sha=h,flag=FLAGS[n],xi=XI,values={},summary={})
    if z['source_sha']!=h:raise RuntimeError('stored partial computation has a different input hash')
    for j in jobs:
        hits=[]
        for th in (0,1,2,3,4,5,6,7,-1,-2,-3,9,10,11):
            ok=True;values=[]
            for i in range(7):
                if i==j:continue
                key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    controls();now=process_time()
                    try:v=both(j,i,th,FLAGS[n]);val=dict(values=v,cpu=round(process_time()-now,2))
                    except ValueError as err:val=dict(chart=str(err))
                    z['values'][key]=val
                    fp.write_text(json.dumps(z,indent=1)+'\n')
                val=z['values'][key]
                if 'chart' in val:ok=False;break
                values.append(val['values'])
            if ok:
                a=np.array(values,dtype=np.int64).sum(axis=0)%P;hits.append((th,a.tolist()))
                print('high',j,'coherent',th,'sum',a.tolist(),flush=True)
            if len(hits)==5:break
        if len(hits)<5:raise RuntimeError('incomplete coherent interpolation')
        k=j-3;labels=[t for t,_ in hits]
        r=[comp(labels,[v[g] for t,v in hits],k) for g in (0,1)]
        assert comp(labels,[v[0] for t,v in hits],4)==[0,0],'fermion must be cubic in coherent spinor'
        z['summary'][str(j)]=r;fp.write_text(json.dumps(z,indent=1)+'\n')
        print('high',j,'projected fermion and splice',r,flush=True)
if __name__=='__main__':main(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [6,5,4])
