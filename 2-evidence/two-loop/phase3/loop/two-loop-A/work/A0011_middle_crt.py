"""Joint regular common numerator in the middle quintic sector on whole conserved pencils.
Multiply all auxiliary little-frame denominators explicitly before exact division."""
from A0011_pencil_crt import pencil,reconstruct,det4,cofactor,fq,Poly,T,J,O,ED,Q,prod,np,controls,W
from A0011_quintic_covariant import pair,polar
from A0011_velocity_source import make
from replay_A0010 import digest
from pathlib import Path
from itertools import combinations
import json
O=np.array(O,int).astype(object);J=np.array(J,int).astype(object)
p8=make(pencil,[('for _ in range(4):','for _ in range(8):')],{})
def arr(v):
    out=np.empty(len(v),object)
    for i,s in enumerate(v):out[i]=s
    return out
def scale(v,c):return arr([x*c for x in v])
def det3(A):
    a,b,c=A;return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def bound(P,rr,e):
    i,j=e;rem=[k for k in range(6) if k not in e];bi=P[:,2*i:2*i+2];bj=P[:,2*j:2*j+2]
    A=np.column_stack((bi,-bj));h=None
    for ix in combinations(range(4),3):
        B=A[list(ix)];g=arr([(-1)**k*det3(np.delete(B,k,axis=1)) for k in range(4)])
        if np.any(g):h=g;break
    assert h is not None and not np.any(A@h)
    def comp(v):
        if v[0]:return v[0],np.array([0,1],object)
        return v[1],np.array([-1,0],object)
    di,ai=comp(h[:2]);dj,aj=comp(h[2:]);m=di*dj;s=bi@h[:2]
    ci=bi@ai;cj=bj@aj;kap=ci@O@cj;assert kap
    B=np.column_stack((*[P[:,2*k:2*k+2] for k in rem],s,scale(ci,dj)+scale(cj,di)))
    fl=[]
    for a,b in zip(rr[::2],rr[1::2]):
        def delta(r):return r[2*i:2*i+2]@h[:2]-r[2*j:2*j+2]@h[2:]
        x,y=delta(a),delta(b);v=scale(b,x)-scale(a,y)
        last=np.empty(2,object);last[0]=v[2*i:2*i+2]@h[:2];last[1]=(v[2*i:2*i+2]@ai)*dj+(v[2*j:2*j+2]@aj)*di
        u=np.concatenate((*[v[2*k:2*k+2] for k in rem],last))
        fl.append(np.vstack((B,u)))
    ms={q:det4(P[:,[2*q[0],2*q[0]+1,2*q[1],2*q[1]+1]]) for q in ED};assert not ms[e]
    K=J;edges=list(combinations(range(5),2));ss={}
    for x,y in edges:
        if y==4:ss[x,y]=-sum(ms[min(rem[x],k),max(rem[x],k)] for k in e)
        else:ss[x,y]=-ms[min(rem[x],rem[y]),max(rem[x],rem[y])]
    def form(edge,k):
        return np.stack([cofactor(L,*edge)@L[:,2*k:2*k+2] for L in fl])
    u=form((0,1),3);v=form((0,2),3);gs=6*sum(x*x for x in ss.values())*polar(u@K@v.T)
    # All GS labels can be chosen among the four true spectators.
    num=Poly([])
    for edge in edges:
        a,b,c=[k for k in range(5) if k not in edge]
        F,G=form(edge,a),form(edge,b)
        tensor=F@K@B[:,2*a:2*a+2].T@O@B[:,2*b:2*b+2]@K@G.T
        power=4 if 4 in edge else 2 if 4 in (a,b) else 0
        num+=ss[edge]*polar(tensor)*m**(4-power)
    den=prod(v for k,v in ms.items() if k!=e);common=-kap**2*den
    def div(x,y):
        z,r=divmod(x,y);assert not r,(e,r.degree());return z
    out=[div(common*gs,m**2),div(common*num,m**6)]
    # An independent exact physical sewing at a regular point of this divisor.
    for t in (2,3,4,5):
        if not den(t) or not m(t):continue
        order=[i,j,*rem];ids=[2*k+a for k in order for a in (0,1)]
        at=lambda z:np.array([Q(str(v(t))) for v in z.flat],object).reshape(z.shape)
        seq=[at(r)[ids] for r in rr]
        check=pair(at(P)[:,ids],[[x,y] for x,y in zip(seq[::2],seq[1::2])])
        assert [Q(str(v(t)/den(t))) for v in out]==check,(e,t,check);break
    else:raise ValueError('no generic sample')
    return out,den
def main():
    controls();join=make(reconstruct,[],dict(pencil=p8,boundary=bound))
    return dict(slices=[join(k) for k in (132,137)],field='Q[X,Y]',sector=2,
      inputs={p.name:digest(p) for p in (Path(__file__),W/'A0011_pencil_crt.py',W/'A0011_soft_pencil.py',W/'A0011_quintic_covariant.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
