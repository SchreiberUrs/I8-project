"""Transport singly shifted split dual tensors into the unit Fock detector frame."""
from B6_splitframe import coord
from B5_soft_mixed_exact import slot,mod,centered,masks,sg,Exact,np
from B6_unit_3321 import sgn
from flint import fmpq_mat
from functools import cache
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from pathlib import Path
from math import lcm,gcd
import json
W=Path(__file__).parent
@cache
def mapped(m):
    perm,ph=coord();ids=[i for i in range(8) if m>>i&1]
    z=[perm[i] for i in ids];assert all(ph[i]%2==0 for i in ids)
    parity=sum(a>b for j,a in enumerate(z) for b in z[j+1:])+sum(ph[i]//2 for i in ids)
    return sum(1<<b for b in z),(-1)**parity
@cache
def embedding(k,d,low):
    if low:
        C=mod(k,d).C;arys=masks(8,2-d);A=fmpq_mat(C.tolist())
    else:
        S=slot(k,d,False,7);C=centered(S.C);arys=masks(8,d);T=fmpq_mat(C.tolist())
        A=T*(T.transpose()*T).inv()
        assert T.transpose()*A==fmpq_mat(np.eye(C.shape[1],dtype=int).tolist())
    rows=[]
    for j in range(A.ncols()):
        v=[]
        for i,a in enumerate(arys):
            c=A[i,j]
            if not c:continue
            u,sign=mapped(a);s=Q(int(c.p),int(c.q))*sign
            if not low:s*=(-1)**(d*(d-1)//2)*sgn(u,255^u);u=255^u
            v.append((u,s))
        rows.append(v)
    return rows
def convert(ks,terms):
    n=len(terms[0][-1]);out=[Counter() for _ in range(n)]
    for deg,js,coeff in terms:
        ds=tuple(deg)
        mats=[embedding(k,d,i==3)[j] for i,(k,d,j) in enumerate(zip(ks,ds,js))]
        # Move the last low factor in front of all high factors.
        s0=(-1)**(sum(ds[:3])*(2-ds[3]))
        for ((a,x),(b,y),(c,z),(l,u)) in product(*mats):
            t=x*y*z*u*s0;key=l+(a<<8)+(b<<16)+(c<<24)
            for r,v in enumerate(coeff):
                if v:out[r][key]+=v*t
    ret=[]
    for d in out:
        den=lcm(*(v.denominator for v in d.values()))
        z={k:int(v*den) for k,v in d.items() if v}
        gc=gcd(*z.values());ret.append({k:v//gc for k,v in z.items()})
    return ret
def read3111():
    row=json.loads((W/'B6-3111-split.json').read_bytes());return convert(row['grading'],row['terms'])
def check_star():
    # The split cotangent charge contracts every original high hole with
    # B[o,k]. Transport into the unit form, where it wedges J U(e_o).
    from B5_soft_clifford_modules import B
    perm,ph=coord()
    for m in range(1,256):
        d=m.bit_count();u,sm=mapped(m);x=255^u;s0=sm*sgn(u,x)*(-1)**(d*(d-1)//2)
        for i in range(8):
            k=i^7;j=perm[i]^1
            if not m>>k&1:assert x>>j&1;continue
            v,sv=mapped(m^(1<<k));t=255^v
            ss=sv*sgn(v,t)*(-1)**((d-1)*(d-2)//2)
            assert x|(1<<j)==t
            assert s0*sgn(1<<j,x)*(-1)**(ph[i]//2)==int(B[i,k])*sgn(1<<k,m^(1<<k))*ss
def main():
    check_star();z=read3111();(W/'B6-3111-unit.json').write_text(json.dumps(z,separators=(',',':'))+'\n')
    print('3111 unit scalar read support',[(len(r),{j:sum((k&255).bit_count()==j for k in r) for j in range(3)}) for r in z],flush=True)
if __name__=='__main__':main()

