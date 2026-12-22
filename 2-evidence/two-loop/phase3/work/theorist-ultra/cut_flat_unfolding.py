"""An exact external unfolding and normal residue for a rank-nine physical cut."""
from cut_cycle_ward import F,HERE,Path,json,sys,sha256,dot,add,neg
from holomorphic_cut_socle import echelon
from random import Random
from itertools import combinations
def solve(A,b):
    m=[[F(t) for t in row]+[F(y)] for row,y in zip(A,b)];piv=[];r=0;n=len(A[0])
    for j in range(n):
        i=next((i for i in range(r,len(m)) if m[i][j]),None)
        if i is None:continue
        m[i],m[r]=m[r],m[i];d=m[r][j];m[r]=[x/d for x in m[r]]
        for i in range(len(m)):
            if i!=r and m[i][j]:
                c=m[i][j];m[i]=[x-c*y for x,y in zip(m[i],m[r])]
        piv.append(j);r+=1
    assert all(not row[-1] for row in m[r:])
    f=[i for i in range(n) if i not in piv];part=[F(0)]*n;ker=[]
    for j,row in zip(piv,m):part[j]=row[-1]
    for k in f:
        v=[F(int(j==k)) for j in range(n)]
        for j,row in zip(piv,m):v[j]=-row[k]
        ker.append(v)
    return part,ker
def vecsum(q,cs):return [sum((c*v[i] for c,v in zip(cs,q)),F(0)) for i in range(len(q[0]))]
def residue(A,B,C,a,b,c):
    # At tau=1, z^2=-A*u-a, w^2=-B*u-b, 2zw=(A+B-C)*u+a+b-c.
    D=A+B-C;d=a+b-c
    quad=(D*D-4*A*B, 2*D*d-4*(A*b+B*a),d*d-4*a*b)
    disc=quad[1]**2-4*quad[0]*quad[2]
    # Multiplication in K[u]/quad. Pair the two simultaneous sign choices above each u.
    # The Jacobian on-shell is -P'(u), using the three shell generators in (u,z,w) order.
    # Verify this algebraically on both coefficients before summing the two pairs.
    jac=(8*A*B-2*D*D,4*(A*b+B*a)-2*D*d)
    assert jac==(-2*quad[0],-quad[1])
    return quad,disc, -F(2,quad[0])
def run(seed=5):
    inp=HERE/'holomorphic-cut-socle.json';d=json.loads(inp.read_bytes())['released']
    g=d['examples']['9']['groups'];h=d['momenta'];x=(2,3,5,7,11);y=(13,17,19,23,29)
    assert g[1][:2]==[0,1] and h[0]==h[1]
    # Nullity on each external leg, conservation, and the extra flat-limit equation.
    constraints=[]
    for i,p in enumerate(h):constraints.append(tuple(v if j==i else 0 for j in range(10) for v in p))
    constraints.extend(tuple(int(i%5==j) for i in range(50)) for j in range(5))
    constraints.append(tuple(y[i%5]*(int(i//5==0)-int(i//5==1)) for i in range(50)))
    _,ker=solve(constraints,[0]*len(constraints));rng=Random(seed)
    bflat=vecsum(ker,[rng.randrange(-4,5) for _ in ker]);Bext=[bflat[5*j:5*j+5] for j in range(10)]
    assert not any(map(sum,zip(*Bext))) and all(dot(a,b)==0 for a,b in zip(h,Bext))
    diff=add(Bext[0],neg(Bext[1]));assert any(diff) and dot(y,diff)==0
    A=[];rhs=[];starts=(x,y,neg(add(x,y)))
    for j,(initial,group) in enumerate(zip(starts,g)):
        hh=initial;bb=(0,)*5
        v=((1,0),(0,1),(-1,-1))[j]
        for i in group:
            A.append(tuple(s*k for s in v for k in h[i]))
            rhs.append(-dot(hh,Bext[i])-dot(bb,h[i]))
            hh=add(hh,h[i]);bb=add(bb,Bext[i])
    part,ker=solve(A,rhs);assert len(ker)==1
    def coeff(v):return (2*dot(x,v[:5]),2*dot(y,v[5:]),2*dot(add(x,y),add(v[:5],v[5:])))
    vals=coeff(ker[0]);const=coeff(part);quad,ds,rs=residue(*vals,*const)
    assert ds and rs==-F(1,3200)
    # The two roots of the squarefree quadratic give four distinct (z,w), since neither square vanishes there.
    for slope,intercept in zip(vals[:2],const[:2]):
        assert slope and quad[0]*intercept**2-quad[1]*slope*intercept+quad[2]*slope**2
    rec=dict(seed=seed,groups=g,x=x,y=y,recoils=[[str(k) for k in row] for row in Bext],
        missing_linear_functional_on_y=list(map(str,diff)),normal_linear=list(map(str,vals)),external_pencil_constants=list(map(str,const)),
        primitive_kernel=list(map(str,ker[0])),particular=list(map(str,part)),quadratic=list(map(str,quad)),root_discriminant=str(ds),
        residue_of_u=str(rs),quotient_symbol_entry_times_residue=str(rs*F(8000,1421)),
        pins={f.name:sha256(f.read_bytes()).hexdigest() for f in (inp,Path(__file__),HERE/'holomorphic_cut_socle.py',HERE/'cut_cycle_ward.py',HERE/'cut-quadratic-symbol.json')})
    print({k:rec[k] for k in ('missing_linear_functional_on_y','normal_linear','external_pencil_constants','quadratic','root_discriminant','residue_of_u','quotient_symbol_entry_times_residue')})
    if '--save' in sys.argv:(HERE/'cut-flat-unfolding.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run()
