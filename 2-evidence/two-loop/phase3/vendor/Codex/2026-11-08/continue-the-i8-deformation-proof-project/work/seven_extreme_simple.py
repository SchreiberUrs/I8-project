"""Closed simple-pair lift of the actual order-three six-plane extreme sectors."""
from itertools import combinations,permutations
from functools import cache
from math import prod
import json,random
import numpy as np
import seven_double_spin_numerators as D
import seven_actual_order3_pair as A
M=D.M;T=D.T;P=D.P;Q=D.Q;J=D.J

def adj(m):
    return np.array([[(-1)**(i+j)*M.S.N.det(np.delete(np.delete(m,j,axis=0),i,axis=1)) for j in range(4)] for i in range(4)],dtype=object)

def polynomial():
    sol,_=A.V.inputs();tabs=A.V.J.tables()
    return [(-8*(x+y),tuple(tag for k,tag in tab)) for (_,tab),x,y in zip(tabs[0],sol[:13],sol[-13:]) if x+y]

def extension(p,m,rows,r,patterns=None):
    ii,jj=0,1
    ks={(0,0):D.mat(p,m,0,0,D.pp(m,1),r),(1,1):-D.mat(p,m,1,1,D.pp(m,0),r),
        (0,1):-D.cross(p,m,0,1),(1,0):D.cross(p,m,1,0)}
    def parts(f):
        a,b=f
        return [(a+1,b+1)] if a else [(0,b+1),(1,b+1)]
    @cache
    def chart(Bi,a,b):
        B=(p,m)[Bi]
        idx=[2*a,2*a+1,2*b,2*b+1];m0=B[:,idx];w=M.S.N.det(m0);ad=adj(m0)
        assert np.array_equal(m0@ad,w*np.eye(4,dtype=object))
        return idx,w,ad@B[:,:4]
    @cache
    def G(s,f):
        z=rows[s];v=np.array([Q(0)]*4,dtype=object)
        for a,b in parts(f):
            idx,w,proj=chart(int(s>=2),a,b);v+=w*z[:4]-z[idx]@proj
        return v.reshape(2,2)
    @cache
    def mass(f):
        return sum(chart(0,a,b)[1] for a,b in parts(f))
    @cache
    def paired(sp,f,g):
        h,v=G(sp,f),G(sp+2,g)
        return sum((1 if i==j else -1)*(h[i]@K@v[j]) for (i,j),K in ks.items())
    total=scalar=Q(0)
    for value,pattern in polynomial() if patterns is None else patterns:
        for perm in permutations(range(6)):
            a,b,c,d,e,f=[tuple(sorted((perm[u],perm[v]))) for u,v in pattern]
            total-=value*mass(e)*mass(f)*paired(0,a,c)*paired(1,b,d)
            scalar+=value*prod(mass(t) for t in (a,b,c,d,e,f))
    return total,scalar

def main():
    G=M.S.frame(428);p,m,g,h,k=M.split(G,np.array(list(map(Q,[2,-3,5,7]))))
    rng=random.Random(148)
    db=json.loads((P.root/'seven-actual-order3-pair-428.json').read_text())
    vac=Q(db['sextic']['0']);assert vac==Q(db['sextic']['65535'])*256
    rr=[]
    for i in range(2):
        rows=[M.tests(B,rng,1)[0] for B in (p,p,m,m)]
        val,scalar=extension(p,m,rows,D.ref(942))
        assert scalar==vac and val==-k*k*vac*prod(z[0]-z[2] for z in rows)
        assert extension(p,m,rows,D.ref(982))[0]==val
        rr.append(str(val))
    pp,mm,*_=T.fixture();rows=[M.tests(B,rng,1)[0] for B in (pp,pp,mm,mm)]
    off=extension(pp,mm,rows,D.ref(942))[0]
    for j,B in enumerate((pp,pp,mm,mm)):rows[j]+=B[j]*Q(-7,3)
    assert off and extension(pp,mm,rows,D.ref(942))[0]==off
    out=dict(patterns=[[str(x),t] for x,t in polynomial()],vacuum=str(vac),cut_reads=rr,off_cut_read=str(off),fourier_high_factor='1/256')
    (P.root/'seven-extreme-simple.json').write_text(json.dumps(out,indent=1));print(out)

if __name__=='__main__':main()
