"""The sixth adjustable positive charge and the recoil enter the free bosonic partner through one horizontal two-form."""
from charged_variable_lift import *
from clebsch_angular_boundary import BAS
from itertools import permutations
def det(M):
    A=[list(map(Q,row)) for row in M];out=Q(1)
    for j in range(len(A)):
        i=next((a for a in range(j,len(A)) if A[a][j]),None)
        if i is None:return 0
        if i!=j:A[i],A[j]=A[j],A[i];out=-out
        c=A[j][j];out*=c
        for i in range(j+1,len(A)):
            if A[i][j]:
                v=A[i][j]/c
                for k in range(j+1,len(A)):A[i][k]-=v*A[j][k]
    return out
def theta(ks,pair):
    a,b=pair;return tuple(Q(int(i==a)*ks[b]-int(i==b)*ks[a],ks[4]) for i in range(4))
def blade2(a,b):
    return [x*b[j]-a[j]*b[i] for i,x in enumerate(a) for j in range(i+1,4)]
def strict_volume(o):
    k=hc.geom();ops=json.loads(hc.LIFT.read_bytes())[4*o]['ops'];out=[]
    negative=[{31:1}]+[G['eps_contract'](j) for j in range(5)]
    for pair in hc.pairs:
        cols=[]
        for j,(leg,ix) in enumerate(ops):
            mask=1<<ix if ix<5 else sum(1<<i for i in hc.pairs[ix-5])
            if j==5:mask=sum(1<<i for i in pair)
            # Physical supertranslation pairing. The shared normalization cancels from the determinant ratios.
            c=G['slash']({1<<i:x for i,x in enumerate(k[leg]) if x},{mask:1})
            cols.append([G['bil'](ep,c) for ep in negative])
        out.append(det(cols))
    kb,ks=k[8+o],k[9-o];v=[kb[i]*ks[j]-kb[j]*ks[i] for i,j in hc.pairs]
    j=hc.pairs.index((0,4));ratio=Q(out[j],v[j]);assert ratio and out==[a*ratio for a in v]
    return out
def test():
    import itertools
    for o in range(2):
        V=strict_volume(o);X=[];Z=[];ks=hc.geom()[9-o]
        for rho in BAS:
            A,_=return_table(rho,o,True)
            for pair,z in zip(hc.pairs,A):
                X.append(blade2(theta(ks,pair),rho));Z.append(z)
        # Six exact basis rows for the input wedge coordinates.
        _,rows=small_rref([list(c) for c in zip(*X)],len(X));assert len(rows)==6
        M=[X[j] for j in rows];basis=[Z[j] for j in rows]
        inv,_=small_rref([r+[Q(i==j) for j in range(6)] for i,r in enumerate(M)],6)
        inv=[z[6:] for z in inv]
        for x,z in zip(X,Z):
            co=[sum(a*r[j] for a,r in zip(x,inv)) for j in range(6)]
            assert not sums(*[(a,b) for a,b in zip(co,basis)],(-1,z))
        for typ in range(2):
            A=[{k:v for k,v in z.items() if k[0]==typ} for z in basis]
            assert rank_data(A,[0]*6)[0]==6
        print('orientation',o,'six-charge volume ratios verified on ten bivectors; wedge factorization on 30 input pairs; each physical species has rank six; reference determinant',V[hc.pairs.index((0,4))],flush=True)
if __name__=='__main__':test()

