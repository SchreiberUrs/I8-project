"""Absolute obstruction for extending the doubly hardened 3222 row through its last middle."""
from B7_3222_last_kernel import Last,ROOT,Z,S,W,add,product,np,Path,sha256,json,fmpz_mat,fmpq_mat,F
from B7_3222_correct import high,low
from B7_3222_second import liftdata
from B6_splitframe import coord
from B5_soft_clifford_modules import B,masks
from collections import defaultdict
from functools import cache
from math import lcm
def unit_spin(ops):
    perm,phase=coord();out={}
    for o in ops:
        j=o^7;out[perm[j]]=int(B[o,j])*(-1)**(phase[j]//2)
    return out
@cache
def obstruction_map(word,ops):
    spin=unit_spin(ops);out=defaultdict(F)
    for i,x in spin.items():
        if not word&(1<<i):continue
        u=word^(1<<i);v=x*(-1)**((word&((1<<i)-1)).bit_count())
        for c,w,z in liftdata(3)[0][u]:
            assert w.bit_count()==1
            out[c]+=v*z*spin.get(w.bit_length()-1,0)
    return [(k,v) for k,v in out.items() if v]
def target(m,raw,ops):
    arr=defaultdict(lambda:defaultdict(F))
    for a,b,w,x in raw:
        c=(w>>16)&255
        if c.bit_count()!=4:continue
        d0=8-(w>>24).bit_count();d2=(4 if b==-1 else 2)-((w>>8)&255).bit_count();d3=(4 if a==-1 else 2)-(w&255).bit_count()
        d=(d0,2,d2,d3);assert sum(d)==6
        coef=F(x)*(-1)**(d0*(d2+d3)+d2*d3)
        for (j,u),(cc,z),(k,v),(l,y) in product(high('large',w>>24),obstruction_map(c,ops),low(b,(w>>8)&255),low(a,w&255)):
            arr[d][j,cc,k,l]+=coef*u*z*v*y
    den=lcm(*(x.denominator for tab in arr.values() for x in tab.values()))
    result={}
    for d,tab in arr.items():
        for ij,x in tab.items():
            if not x:continue
            wt=tuple(sum(int(m.module(d,i).weights[ij[i],j]) for i in range(4)) for j in range(3))
            assert wt in [add(W[o],W[p]) for o,p in product(ops,repeat=2)]
            key=d,wt
            if key not in result:result[key]=np.zeros(len(m.indices(d,wt)[0]),np.int64)
            result[key][m.indices(d,wt)[1][ij]]=int(x*den)
    return den,result
def blocks(m,ops):
    seq={};n=0;keys=[]
    for d in m.ds(5):
        H=m.highest(d,S);w=H.shape[1]
        if not w:continue
        den,L=m.lowspin(d,H)
        states={7:(S,den*H),0:((-1,-1,-1),L)}
        for a in ops:
            wt,vec=states[a]
            for o in ops:
                for e,v in m.operate(d,wt,vec,o,True).items():
                    if np.any(v):seq.setdefault((e,add(wt,W[o])),[]).append((n,v))
        n+=w;keys.extend([d]*w)
    return seq,n,keys
def run():
    m=Last();pa=ROOT/'B7-3222-two-hardened.json';raw=json.loads(pa.read_bytes())['double_shifted']
    ops=(0,7);den,rhs=target(m,raw,ops);seq,n,keys=blocks(m,ops);G=fmpz_mat(n+1,n+1)
    for key in sorted(set(rhs)|set(seq)):
        d,wt=key;A=np.zeros((len(m.indices(d,wt)[0]),n+1),np.int64)
        for j,v in seq.get(key,[]):A[:,j:j+v.shape[1]]+=v
        if key in rhs:A[:,-1]=rhs[key]
        bound=int(np.abs(A).max(initial=0))
        if len(A)*bound*bound<2**62:G+=fmpz_mat((A.T@A).tolist())
        else:
            V=fmpz_mat(A.tolist());G+=V.transpose()*V
    rank=G.rank();r=117;assert rank in (r,r+1)
    out=dict(primitive_dimension=n,image_rank=r,augmented_rank=rank,denominator=den,nonzero_target_coordinates=sum(int(np.count_nonzero(v)) for v in rhs.values()),
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (pa,Path(__file__),ROOT/'B7-3222-last-kernel.json')})
    if rank==r:
        R,_=fmpq_mat(G).rref();v=[F(0)]*n
        for row in R.tolist():
            j=next((j for j,x in enumerate(row) if x),None)
            if j is not None:
                assert j<n
                v[j]=F(str(row[-1]))/den
        sol=fmpq_mat([[str(x)] for x in v]+[[str(F(-1,den))]])
        assert not any(fmpq_mat(G)*sol)
        out['coefficients']=list(map(str,v))
    dst=ROOT/'B7-3222-last-lift.json';dst.write_text(json.dumps(out,indent=1)+'\n')
    print('last middle hardening',r,rank,out['nonzero_target_coordinates'],sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
