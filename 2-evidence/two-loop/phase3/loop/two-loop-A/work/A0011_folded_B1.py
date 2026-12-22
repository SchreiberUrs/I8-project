"""Physical h0,h1 stationary-source contraction on an actual B1 perpendicular cut."""
from A0011_folded_local import *
from A0011_transverse_rows import frame as raw,do,bw,W,read,digest,controls
from A0011_velocity_source import cut,frame,install
from A0010_modstate import pa,pb
from flint import nmod_mat
from pathlib import Path
import json
from A0011_folded_local import push,mp
F=central.F
@cache
def Rrows(channel,j):
    r=raw(channel);c=j-2;n=3 if j==6 else 5;d,ls=do(r[c],j-3,n,'raise')
    return {k:red(Q(v,840*d)) for k,v in ls.items()}
def evaluate(L,sources):
    F.setring((0,));ll=np.array([F.const(x) for x in L.flat],object).reshape(L.shape);R,K=F.dar(ll,cut.JL)
    DD=np.column_stack((cut.JL@ll.T,K));M=F.pack(DD)[0]
    H=central.fast(central.covariants(ll,R))[0].reshape(2,21,21)
    @cache
    def vector(m):
        ix=[k for k in range(12) if m>>k&1];assert len(ix)==6
        return np.array([int(nmod_mat(M[np.ix_(ix,[0,1,2,3,4+a,4+b])].tolist(),P).det()) for a,b in cut.AB],np.int64)
    @cache
    def pair(a,b):
        v,w=vector(a),vector(b)
        return ((v[pa]*w[pb]+v[pb]*w[pa])%P*((P+1)//2))%P
    vals=[]
    for z in sources:
        ts=[(k,v) for k,v in z.items() if k[0].bit_count()==6]
        if not ts:vals.append([0,0]);continue
        l=np.stack([pair(*k[:2]) for k,v in ts]);r=np.stack([pair(*k[2:]) for k,v in ts]);ws=np.array([v for k,v in ts],np.int64)
        vals.append([int((np.sum((l@h%P)*r,axis=1)%P)@ws%P) for h in H])
    return vals
def direct(j,i,sc,th,ud):
    install();F.setring((0,))
    class Finite:
        h=staticmethod(F.h);const=staticmethod(F.const);solve3=staticmethod(F.solve3);dar=staticmethod(F.dar)
        @staticmethod
        def setring(_):F.setring((0,))
        @staticmethod
        def var(n):
            return F.const(0 if n==4 else sc[([j]+[k for k in range(3,7) if k!=j])[n]-3])
    with frame(Finite,j,i,0) as fn:ll,R,rf,pre,s=fn(j,i,4,th,central.XI,None,ud)
    words,pp,tab=central.detector(1,'psi'+str(j-3));x=central.minors(j,i,rf,s,words);v=central.pull(x,pp,tab)
    H=central.fast(central.covariants(ll,R))
    return (int(F.h(pre))*F.mul(H,v[:,None,:])[0].sum(axis=-1)%P).tolist()
def run(j,i,th,ud):
    sc=list(map(Q,(2,3,5,7)));L,a,b=aggregate(Rrows('y',j),j,i,sc,th,ud)
    sy,sdy=evaluate(L,[a,b])
    t=sc[j-3];s=sc[i-3] if i>=3 else Q(1);fac=red(t**2*s**3)
    direct_y=direct(j,i,sc,th,ud)
    assert [(x*fac)%P for x in sy]==direct_y,(sy,direct_y,fac)
    r=Counter(Rrows(0,j));push(r,Rrows(3,j),-1);l,a,b=aggregate(mp(r),j,i,sc,th,ud)
    assert np.array_equal(l,L)
    v,dv=evaluate(L,[a,b]);assert not any(sdy) and not any(v),(sdy,v)
    return dict(mark=j,emitter=i,theta=th,direction=ud,scales=list(map(str,sc)),
        same_plane_independent=direct_y,perpendicular_ordinary=v,odd_derivative_of_longitudinal=sdy,
        B1_perpendicular_with_threefold_trace=[(-3*fac*x)%P for x in dv],perpendicular_sixfield_support=len(b))
if __name__=='__main__':
    import sys
    controls();j,i=map(int,sys.argv[1:3]);print(json.dumps(run(j,i,1,(2,3,-1,4)),indent=1))

