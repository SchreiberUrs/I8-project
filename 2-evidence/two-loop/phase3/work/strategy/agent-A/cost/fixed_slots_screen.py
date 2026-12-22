"""Test exact-model modular visibility while fixing selected physical polarization slots at one center."""
from functools import cache
from itertools import combinations,product
from time import process_time
import argparse,json
from ray_incidence_screen import reduce
from single_site_selection import inttable
from single_site_tensor import COST,check_stop,read,np,FREQ,DIMS,angular,lift,project
from one_center_upper import primitive
from flint import nmod_mat
from bench_b21_join import single_core
def directions():
    data=read(COST/'single-site-kernels.json')['frequencies'];result=[]
    for i,row in enumerate(data):
        rr=[tuple(x['x']) for x in row['directions'][:4]]
        for h in FREQ[:5]:
            q=project(i,h)
            if any(q):rr.append(primitive(q)[0])
        result.append(list(dict.fromkeys(rr)))
    return result
def apply(t,axis,f,p):
    y=np.moveaxis(t,axis,0);return (f@y.reshape(y.shape[0],-1)%p).reshape(y.shape[1:])
def rank(a,p):
    if not np.any(a[:,-1]):return 0,False
    a=a[np.any(a,axis=1)];r=nmod_mat(a.tolist(),p).rank()
    if r==len(a):return r,nmod_mat(a[:,:-1].tolist(),p).rank()<r
    return r,nmod_mat(a[:,:-1].tolist(),p).rank()<r
def main():
    ap=argparse.ArgumentParser();ap.add_argument('depth',type=int,choices=[1,2,3,4]);ap.add_argument('--prime',type=int,default=1009)
    ap.add_argument('--start',type=int,default=0);ap.add_argument('--count',type=int,default=20);ap.add_argument('--cap',type=int,default=120)
    z=ap.parse_args();check_stop();single_core();p=z.prime;st=process_time()
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);V=inttable(f['aux'])
    A,ra=reduce(np.asarray(base%p,np.int64),np.asarray(V%p,np.int64),p);A=A.reshape(DIMS+(-1,))
    opt=directions();fs=[[np.array([int(v)%p for v in angular(i,lift(i,x))],np.int64) for x in rr] for i,rr in enumerate(opt)]
    allout=[];total=0;part=[];stop=False
    for dims in list(combinations(range(6),z.depth))[z.start:z.start+z.count]:
        good=[];ranks={};batch=0
        def rec(y,picked,depth):
            nonlocal total,batch,stop
            if stop:return
            if depth==len(dims):
                rr,yes=rank(y.reshape(-1,y.shape[-1]),p);total+=1;batch+=1;ranks[rr]=ranks.get(rr,0)+1
                if yes:good.append([rr,picked])
                if total%32==0:
                    check_stop()
                    if process_time()-st>z.cap:stop=True
                return
            axis=dims[depth]
            for j,v in enumerate(fs[axis]):
                if stop:break
                rec(apply(y,axis-depth,v,p),picked+[j],depth+1)
        rec(A,[],0);entry=dict(slots=dims,checked=batch,positive=len(good),best=sorted(good)[:32],ranks=ranks,finished=not stop)
        part.append(entry);allout.extend((r,dims,sel) for r,sel in good)
        print('fixed',dims,'checked',batch,'source',len(good),'best',min((r for r,s in good),default=None),'CPU',round(process_time()-st,1),flush=True)
        if stop:break
    result=dict(depth=z.depth,prime=p,option_vectors=opt,groups=part,top=sorted(allout)[:100],checked=total,retained=len(allout),cpu_s=process_time()-st)
    check_stop();(COST/f'fixed-slots-{z.depth}-{p}-{z.start}.json').write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
