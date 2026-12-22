"""First five-dimensional gravitino polar read from actual pair residues.
For one soft high leg j project onto the highest spin-3/2 state with fixed
coherent column v. The last leg is the conjugate extremal gravitino.
The two-state current is a first derivative of a common Lagrangian Slater
graph, so it can be evaluated directly on the physical primitive sextic.
"""
from A0010_sew import F,np,mat,fixture,J,O,pf,momentum,angular_vector,controls,json,Path
from A0010_angular import solve3
from A0010_jets import Jet,head,drop,value
def scalar_mul(a,x):return np.asarray(a,dtype=object)*x
def ds(A,b):
    for ix in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)):
        m=A[list(ix)];v=b[list(ix)]
        def det(B):
            x,y,z=B.T
            return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
        d=det(m)
        if not head(d):continue
        coeff=[]
        for i in range(3):
            n=m.copy();n[:,i]=v;coeff.append(det(n)/d)
        assert np.array_equal(A@coeff,b)
        return coeff
    raise ValueError('rank of emitter soft plane')
def setup(others,j,theta,kappa,direction,refs=(0,1)):
    scales=list(map(F,others));scales[j-3]=F(0);a=fixture(scales)
    scales[j-3]=F(1);b=fixture(scales)
    base=[];der=[]
    for x,y in zip(a,b):base.append(x);der.append(y-x)
    # Coherent rotation of the low positive spin: the second column is selected.
    lo=6;gl=mat([[1,kappa],[0,1]]);base[lo]=base[lo]@gl;der[lo]=der[lo]@gl
    v,w=(b[j]@mat([[1,0],[theta,1]])).T;u=angular_vector(v,direction)
    rc=[];cc=[]
    for idx in refs:
        B=base[idx]
        x,y=B.T;f=v@O@x;g=v@O@y
        rc.append(f*y-g*x);cc.append((f,g))
    c=solve3(np.column_stack((rc[0],rc[1],v)),-u)
    extra=[0*q for q in base]
    for n,i in enumerate(refs):extra[i]=c[n]*np.outer(v,cc[n])
    return base,der,extra,v,w,u
def residue(data,j,i,source,emitter_scale=None):
    b,d,e,v,w,u=data;t=Jet(0,1);C=Jet(0,0,1)
    def frame(i,z):return b[i]+(d[i]+scalar_mul(e[i],z))*t
    def mass(z):return pf(momentum(np.column_stack((v,w+scalar_mul(u,z))))+momentum(frame(i,z)))
    m=mass(0);s=mass(1)-m
    if not head(s):raise ValueError('moving angular pole is at infinity')
    z=-m/s;bi=frame(i,z);ww=w+scalar_mul(u,z)
    D,k0,k1=ds(np.column_stack((v,bi)),ww)
    k=np.array([k0,k1],dtype=object)
    f=np.array([-1/k1,0] if emitter_scale is not None or not head(k0) else [0,1/k0],dtype=object)
    g=np.column_stack((k,f));aa,ci=(bi@g).T
    keep=[k for k in range(7) if k not in (j,i)]
    L=np.column_stack((aa,ci-scalar_mul(v,t),*[x for h in keep for x in frame(h,z).T]))
    gamma=-v@O@ci
    assert not np.any(L@np.kron(np.eye(6,dtype=int),J)@L.T)
    # Five fixed pure gravitons, followed by the two mixed graph rows.
    X=np.zeros((7,14),dtype=object);labels=[k for k in range(7) if k not in (j,6)]
    for n,h in enumerate(labels):X[n,2*h+int(h>=2)]=1
    # Columns of j are ALREADY aligned. Counterterm in row 6 only affects C^2.
    X[5,2*j]=1;X[5,13]=C
    X[6,2*j+1]=C;X[6,12]=1
    U=X[:,2*j:2*j+2];W=X[:,2*i:2*i+2]@g
    q,rows=drop(np.column_stack((U[:,0],U[:,1]+W[:,1],*[x for h in keep for x in X[:,2*h:2*h+2].T])),(U[:,0]-W[:,0]).reshape(-1,1),1)
    if not q:return [Jet() for n in range(9)]
    return [r*(-gamma**2*q**4/m) for r in value(L,rows,source)]
def read(others,j,theta,kappa,direction,source=True):
    data=setup(others,j,theta,kappa,direction);out=[Jet() for i in range(9)]
    for i in range(7):
        if i!=j:
            controls();v=residue(data,j,i,source)
            out=[x+y for x,y in zip(out,v)]
    return [[str(z.q[k]) for z in out] for k in (2,3)]
if __name__=='__main__':
    test=[2,3,5,7];dirs=[[2,3,-1,4],[-3,1,5,2]]
    vals=[read(test,3,1,2,u) for u in dirs]
    assert vals[0]==vals[1],vals
    print(json.dumps(dict(soft_leg=3,theta=1,kappa=2,scales=test,angular_directions=dirs,
            leading=vals[0][0],subleading=vals[0][1]),indent=2))
