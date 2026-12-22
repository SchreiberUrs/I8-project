"""The screened 10C B10 term on actual one-point detector waves. The long
CS trace is boost -2, so the short pair must supply two upper vector indices.
"""
from A0012_onepoint_contact import *
from A0012_integer_jets import rawCS,free,csr,csr_matrix,zm,zmul,zpair,zt
from A0012_physical_kernels import M3,IX3,weightsign,exterior,vec,np
from A0012_multiray_period import perf_counter
from functools import cache
from random import Random
from math import prod
def wt(m):return (m&31).bit_count()-((m>>5)&31).bit_count()
def unit_current(t,tag):
    return to_int({k:v for k,v in t.items() if wt(k)==tag})
@cache
def opR():
    v=sparse(R);tab={}
    for j,m in enumerate(M3):
        it=interior(v,{m:1})
        out=exterior(vec(R+(0,)*6),it)
        for k,u in out.items():tab[IX3[k],j]=u
    return csr([i for i,j in tab],[j for i,j in tab],list(tab.values()),(165,165))
@cache
def vertices(row,ori,a):
    H,V,P=chart();ff,_=vp.load_public();A=8+ori;S=9-ori
    bs,ph,_=sector(P,H,V,ori,a);pol={}
    for i in range(8):pol[i]=unit_current(form(H[i],tuple(ff[row][2][i])+(0,))[1][1],-3)
    pol[A]=unit_current(bs,3);pol[S]=unit_current(ph['C'],-1)
    out={}
    for j in range(10):
        ext=tuple(H[j])+(0,)*6
        out[j]=tuple((free()[0]@rawCS(pol[j][0],unit(11,i),ext)).tocsr() for i in range(5))
    return H,out,prod(x[1] for x in pol.values())
def mat(J,k):
    return sum((a*q for a,q in zip(J,k) if q),csr_matrix((165,165),dtype=np.int64))
def evaluate(row,ori,a,path,q,exact=False):
    H,J,fac=vertices(row,ori,a);k=q;M=zm(opR()) if exact else opR()
    for j in path:
        D=mat(J[j],k)
        if exact:
            M=zmul(zm(D),M)
            if not M:return 0
        else:
            M=D@M;M.data%=65537;M.eliminate_zeros()
            if not M.nnz:return 0
        k=add(k,H[j])
    if exact:return sum(int(x.diagonal().sum())*(2**20)**i for i,x in enumerate(M) if x is not None)
    return int(M.diagonal().sum())%65537
def pilot(trials=1200):
    rng=Random(13256);f,w=vp.load_public();rows=[j for j,z in enumerate(w) if z];q=(2,-1,3,5,2)
    t=perf_counter();out=[];nz=0
    for i in range(trials):
        row=rows[i%8];ori=(i//8)%2;a=(i//16)%4;path=list(range(10));rng.shuffle(path)
        v=evaluate(row,ori,a,tuple(path),q)
        if v:
            nz+=1
            if len(out)<6:
                z=evaluate(row,ori,a,tuple(path),q,True);assert z%65537==v
                out.append([row,ori,a,path,q,v,str(z),str(vertices(row,ori,a)[2])])
        if len(out)>=6:break
    return dict(tested=i+1,nonzero=nz,examples=out,seconds=perf_counter()-t)
if __name__=='__main__':print(json.dumps(pilot(),indent=2))

