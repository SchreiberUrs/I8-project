"""Independent fixed-H9 field-strength and Clifford evaluation, and trace of the nine angular Gram residues."""
from B8_nine_plane_d9 import W,PACK,ZipFile,json,sha256,canonical,add,sc,inner,reflect,unit,mat_normal,Q
from B8_plane_reconstruct import gamma,axis,Mat,eye
from B9_plane_contact import sample
from flint import fmpq_poly as Pol, fmpq
from math import prod
from itertools import combinations,permutations
from pathlib import Path

def F(x):
    return fmpq(x.numerator,x.denominator) if isinstance(x,Q) else fmpq(x)

def spin(v):
    return gamma(Mat(11,1,[F(x) for x in v]+[0]))
def scalar(x):
    return Q(str(x))
def pairing(x,y):
    return inner(x,y)
def symproj(x,y,m):
    return inner(x,m)*inner(y,m)/Q(inner(m,m))
def det4(rows,cols):
    mat=[[inner(x,y) for y in cols] for x in rows]
    s=0
    for p in permutations(range(4)):
        sg=(-1)**sum(x>y for x,y in combinations(p,2))
        s+=sg*prod(mat[i][j] for i,j in enumerate(p))
    return s

def field_eval(g,row):
    h,a,b=sample(g,row['epsilon']);n=mat_normal(h,b)
    t=Q(2,inner(n,n));N=tuple(n[:5])+sc(t,n[5:])
    m=add(unit(4),unit(9))
    if inner(N,m)==2:N=sc(-1,N)
    w=add(N,m,-1);d=inner(w,w);v=add(unit(0),unit(5),d/2)
    rot=lambda x:reflect(reflect(x,w),v)
    zero=(0,)*5
    p=[tuple(hh)+sc(t,bb) for hh,bb in zip(h,b)];q=list(map(rot,p))
    assert all(inner(x,m)==inner(x,x)==0 for x in q)
    u=[rot(zero+tuple(x)) for x in row['scalar_vectors']]
    pol=[[rot(zero+tuple(x)) for x in face] for face in row['form_vectors']]
    charges=spin(v)*spin(w)/F(d)
    back=spin(w)*spin(v)/F(d);assert charges*back==eye(32)
    top=axis(32,31)
    old_h=tuple(h[7])+zero
    chi=charges*spin(old_h)*top/2
    bra=top.transpose()*back
    assert spin(q[7])*chi==0*chi and spin(u[7])*chi==0*chi
    for i in range(10):
        j=unit(i)
        assert scalar((bra*spin(j)*chi)[0,0])==inner(j,rot(old_h))
    f=[(q[i],*pol[i-8]) for i in (8,9)]
    ff=0
    for I in combinations(range(8),3):
        testers=(m,*(q[i] for i in I))
        ff+=det4(f[0],testers)*det4(f[1],testers)/Q(inner(m,m))
    k=prod(symproj(x,x,m) for x in u[:7])*inner(q[8],q[9])**6*ff
    bos=k*symproj(u[7],rot(zero+tuple(b[7])),m)
    rigid=k*inner(m,u[7])*scalar((bra*spin(m)*chi)[0,0])/Q(inner(m,m))
    assert t*bos==Q(row['bosonic_s_minus_one']) and rigid==Q(row['rigid_s_zero'])==-t*bos
    return str(t),str(rigid)

def hermite(num,g):
    d=g.derivative()
    one,iv,_=d.xgcd(g);assert one==Pol([1])
    polys=[]
    for n in range(9,1,-1):
        b=(-num*iv/(n-1))%g
        cols=b.derivative()*g-(n-1)*b*d
        num,rem=divmod(num-cols,g);assert rem==0
        polys.append(b)
    r=(num*iv)%g
    x=Pol([0,1]);trace=sum(((x**j*r)%g)[j] for j in range(9))
    return trace,r
def main():
    src=W/'B9-plane-contact.json';data=json.loads(src.read_bytes());rr=data['results']
    with ZipFile(PACK) as z:g=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]
    fixed=[field_eval(g,r) for r in rr]
    q=lambda name:Pol(list(map(int,rr[0][name])))
    G=q('angular_gram');trace,roots=hermite(q('angular_numerator'),G)
    assert scalar(trace)==Q(rr[0]['bosonic_s_minus_one'])
    result=W/'B9-contact-replay.json';result.write_text(json.dumps(dict(
        fixed_radii_and_ward=fixed,residue_field='Q[x] modulo the primitive angular Gram polynomial',
        local_residue_coefficients=list(map(str,roots.coeffs())),trace_of_nine_G_union=str(trace),
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,W/'B9_plane_contact.py',W/'B8_plane_reconstruct.py',PACK)}),
        separators=(',',':'))+'\n')
    print('two independent fixed-plane spin reads; trace agrees with exact s^-1 coefficient',
         sha256(result.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    main()
