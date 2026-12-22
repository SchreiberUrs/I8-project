"""Strict CJS pure-graviton four/five-point trees from the Ricci tensor in sharp transverse gauge."""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from A0005_seven_cut import det, dot, scale, eh, EXT, cut, VTX
from A0005_triple_cut import mat,pair

g0=np.array([[0,0,0,F(1,2)],[0,0,F(-1,2),0],[0,F(-1,2),0,0],[F(1,2),0,0,0]],dtype=object)
gup=4*g0
def zz(*s): return np.zeros(s,dtype=object)
def subsets(mask):
    v=mask
    while v:
        yield v
        v=(v-1)&mask
def einstein(p,neg,root=0,shiftref=0):
    # The four-plane times flat seven spectator axes is a consistent Ricci ansatz.
    q=next((x+shiftref,x+shiftref+1) for x in range(1,30) if all(det((x+shiftref,x+shiftref+1),v[0]) for v in p))
    u=next((x+shiftref+3,x+shiftref) for x in range(1,30) if all(det((x+shiftref+3,x+shiftref),v[1]) for v in p))
    eps=[(v[0],scale(u,F(1,det(v[1],u)))) if i in neg else (scale(q,F(1,det(q,v[0]))),v[1])
         for i,v in enumerate(p)]
    e=np.array([mat(v) for v in eps],dtype=object)
    mom=np.array([mat(v) for v in p],dtype=object)
    assert not np.any(sum(mom))
    leg=[i for i in range(len(p)) if i!=root]
    n=len(leg); full=(1<<n)-1
    flat=np.eye(4,dtype=object)
    h={};inv={0:gup};low={};gam={};tr={}
    for mask in sorted(range(1,full+1),key=int.bit_count):
        cur=sum(mom[k] for j,k in enumerate(leg) if mask>>j&1)
        pc=g0@cur
        den=pc@cur
        h[mask]=zz(4,4)
        if mask.bit_count()==1:
            k=leg[mask.bit_length()-1]
            h[mask]=np.outer(g0@e[k],g0@e[k])
        def compute():
            inv[mask]=-gup@sum(h[b]@inv[mask^b] for b in subsets(mask))
            # low[a,mu,nu], one lower first-kind Christoffel index a.
            der=pc[:,None,None]*h[mask][None,:,:]
            low[mask]=(der.swapaxes(0,1)+der.transpose(1,2,0)-der)*F(1,2)
            gam[mask]=sum((inv[mask^b]@low[b].reshape(4,16)).reshape(4,4,4) for b in subsets(mask))
            tr[mask]=sum(gam[mask][i,i,:] for i in range(4))
            ri=sum(pc[i]*gam[mask][i] for i in range(4))-np.outer(tr[mask],pc)
            for b in subsets(mask):
                c=mask^b
                if c:
                    ri+=sum(tr[b][i]*gam[c][i] for i in range(4))
                    # Matrix trace in the internal a,b indices.
                    for i,j in product(range(4),repeat=2):
                        ri[i,j]-=sum((gam[b][:,j,:]*gam[c][:,i,:].T).flat)
            assert np.array_equal(ri,ri.T)
            return ri
        residual=compute()
        if mask==full:
            return -e[root]@residual@e[root]
        if mask.bit_count()>1:
            assert den
            T=flat-np.outer(pc,cur)*F(1,den)
            h[mask]=T@residual@T.T*F(2,den)
            residual=compute()
        assert not np.any(residual), (mask,residual)
    raise AssertionError

def main():
    results=[]
    mm=cut((0,1))
    for ends,typ in zip(VTX,['M','A','M','A','M','A']):
        p=[(scale(mm[k][0],sg),mm[k][1]) for k,sg in ends]
        neg=[0,1] if typ=='M' else [2]
        assert einstein(p,neg)==eh(p,neg)
    for ni in combinations(range(4),2):
        v=einstein(EXT,ni)
        k,l=sorted(set(range(4))-set(ni))
        K=det(EXT[ni[0]][0],EXT[ni[1]][0])**4*det(EXT[k][1],EXT[l][1])**4
        stu=prod4=[2*dot(EXT[0],EXT[i]) for i in (1,2,3)]
        ratio=v*stu[0]*stu[1]*stu[2]/K
        results.append(['four',ni,str(v),str(ratio)])
    for a,b,x,y in [(2,3,1,-2),(3,4,2,7),(-2,5,1,4)]:
        r=[(1,0),(0,1),(a,b)]
        S=(1+a*a,a*b,a*b,1+b*b)
        A,B=pair(S,x,y,1)
        p=[A,B]+[(scale(z,-1),z) for z in r]
        for parity in (False,True):
            for root in (0,3):
                source=[(w,v) for v,w in p] if parity else p
                v=einstein(source,[0,1],root,root)
                angles=[det(z[0],source[0][0])*det(z[0],source[1][0]) for z in source[2:]]
                pred=F(det(source[0][0],source[1][0])**6*sum(angles),
                         angles[0]*angles[1]*angles[2])
                results.append(['five',a,b,x,y,parity,root,str(v),str(v/pred)])
    assert len({row[-1] for row in results if row[0]=='four'})==1
    assert len({row[-1] for row in results if row[0]=='five'})==1
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),direct=results),indent=2))
if __name__=='__main__':
    main()
