"""Middle-sector signed boundary polynomials on a full physical pencil.
One scale M clears the two little complements. Exact division by M^30
uses the 24 physical spinors, four testers and squared cubic factor."""
from A0011_pencil_crt import *
import A0011_quintic_covariant as C
from types import FunctionType
from functools import reduce
five=FunctionType(C.five.__code__,dict(C.five.__globals__,J=np.asarray(C.J,dtype=int).astype(object),O=np.asarray(C.O,dtype=int).astype(object)))
def scale(A,h):
    z=np.empty(A.shape,dtype=object)
    for idx in np.ndindex(A.shape):z[idx]=A[idx]*h
    return z
def det3(A):
    a,b,c=A
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
def common(A,B):
    L=np.column_stack((A,-B));hs=[]
    for ix in combinations(range(4),3):
        mat=L[list(ix)]
        h=[(-1)**j*det3(np.delete(mat,j,axis=1)) for j in range(4)]
        if not any(h):continue
        g=reduce(lambda a,b:a.gcd(b),[q for q in h if q])
        h=[q//g for q in h];z=next(x.leading_coefficient() for x in h if x)
        h=[q/z for q in h]
        hs=h;break
    if not hs:raise ValueError('rank at most two on the entire selected line')
    assert not any(sum(L[i,j]*hs[j] for j in range(4)) for i in range(4))
    return hs[:2],hs[2:]
def apply(A,h):return scale(A[:,0],h[0])+scale(A[:,1],h[1])
def joined_rows(b):
    return [[b[j],b[(j+1)%4]+2*b[(j+2)%4]] for j in range(4)]
def mid(P,rows,cut):
    i,j=cut;spec=[k for k in range(6) if k not in cut]
    ix=[2*k+h for k in spec for h in range(2)];A,B=[P[:,2*k:2*k+2] for k in cut]
    hi,hj=common(A,B);s=apply(A,hi);assert np.array_equal(s,apply(B,hj))
    def choice(h):return min((q for q in range(2) if h[q]),key=lambda q:h[q].degree())
    a,b=choice(hi),choice(hj);u,v=hi[a],hj[b];M=u*v
    ca=(-1)**a*A[:,1-a];cb=(-1)**b*B[:,1-b]
    O5=np.asarray(O,dtype=int).astype(object);kap=ca@O5@cb
    child=np.column_stack((scale(s,M),scale(ca,v)+scale(cb,u),scale(P[:,ix],M)))
    J5=np.asarray(T.little(5),dtype=int).astype(object)
    assert not np.any(child@J5@child.T)
    ws=[]
    for rs in rows:
        data=[]
        for r in rs:
            ai=hi[0]*r[2*i]+hi[1]*r[2*i+1];bj=hj[0]*r[2*j]+hj[1]*r[2*j+1]
            out=np.empty(10,dtype=object);out[0]=M*ai
            out[1]=(-1)**a*r[2*i+1-a]*v+(-1)**b*r[2*j+1-b]*u
            out[2:]=scale(r[ix],M);data.append((ai-bj,out))
        (dr,r0),(dv,v0)=data;w=scale(v0,dr)-scale(r0,dv)
        assert not (child@J5@w).any();ws.append([w])
    m={e:det4(P[:,[2*e[0],2*e[0]+1,2*e[1],2*e[1]+1]]) for e in ED}
    assert not m[cut]
    den=prod(z for e,z in m.items() if e!=cut);vals=five(child,ws);out=[]
    for z in vals:
        q,rem=divmod(-kap**2*den*z,M**30);assert not rem,(cut,rem.degree())
        out.append(q)
    return out,den
def math_boundary(P,rows,cut):
    ds=joined_rows(rows);p,D=mid(P,ds,cut)
    # Independent original signed cubic times corrected canonical 4D child
    # at a nontrivial rational point on each entire divisor.
    for n in (1,2,-1,3):
        if not D(n):continue
        def ev(A):return np.array([Q(str(z(n))) for z in A.flat],dtype=object).reshape(A.shape)
        a,b=cut;ord=[a,b]+[k for k in range(6) if k not in cut];ix=[2*j+h for j in ord for h in range(2)]
        PP=ev(P)[:,ix];rr=[[ev(r)[ix] for r in arr] for arr in ds]
        try:v=C.pair_canon(PP,rr)
        except (ValueError,AssertionError,ZeroDivisionError):continue
        assert [Q(str(z(n)/D(n))) for z in p]==v
        break
    else:raise ValueError(('no independent signed check',cut))
    return p,D
joined=FunctionType(reconstruct.__code__,dict(reconstruct.__globals__,boundary=math_boundary))
def main():
    controls();return dict(slices=[joined(k) for k in (132,137)],degree=2,seed_order='positive E, physical Cayley phase as in NOTE 8',
        sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0011_quintic_covariant.py',W/'A0011_pencil_crt.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

