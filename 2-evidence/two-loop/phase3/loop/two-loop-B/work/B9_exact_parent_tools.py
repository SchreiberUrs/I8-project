"""Integer orbit tables and rational hard-frame evaluation for common first-height attachments."""
from B9_parent_jet import *
from B9_upper_firstjet import mat,cols,Mat,F,vol
from B9_rank3_strict import eye
from flint import fmpq,fmpz
from math import lcm
def compile_variant(source,dest,edits):
    code=W/(source+'.cs');dst=root/(dest+'.cs');exe=root/(dest+'.exe')
    s=code.read_text()
    for a,b in edits:
        assert a in s,(a,source);s=s.replace(a,b)
    if not dst.exists() or dst.read_text()!=s:dst.write_text(s)
    if not exe.exists() or exe.stat().st_mtime<dst.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/checked+','/optimize+','/out:'+str(exe),str(dst)],cwd=root,env=environment(),check=True)
    return exe
def raw_exe():
    return compile_variant('B9RawJet','B9ExactRawJet',[
        ('class B9RawJet','class B9ExactRawJet'),('var AX=new int[dots*n]','var AX=new long[dots*n]'),
        ('int v=Res(A[w*dots+z]-A[z*dots+w])','long v=A[w*dots+z]-A[z*dots+w]'),
        ('(AX[w*n+j]%P)','AX[w*n+j]'),('output.Write((UInt16)Res(v))','output.Write(v)')])
def grad_exe():
    return compile_variant('B9AffineScalar','B9ExactAffineScalar',[
        ('class B9AffineScalar','class B9ExactAffineScalar'),('coeff[j]=Mod(words.ReadInt32(),p)','coeff[j]=words.ReadInt32()'),
        ('int[] pre=new int[deg+1]','long[] pre=new long[deg+1]'),('(int)((long)pre[i]*d[edge[z+i]]%p)','pre[i]*d[edge[z+i]]'),
        ('int suffix=1','long suffix=1'),('int e=edge[z+i],val=(int)((long)pre[i]*suffix%p)','int e=edge[z+i];long val=pre[i]*suffix'),
        ('suffix=(int)((long)suffix*d[e]%p)','suffix=suffix*d[e]'),('output.Write(Mod(total,p))','output.Write(total)'),
        ('output.Write(Mod(q,p))','output.Write(q)')])

def square_data(h,c,tag,m=9):
    I=edges(m);n=len(I)
    ds=np.array([int(fmpz_mat([h[i] for i in s]).det()) for s in I],dtype=np.int32)
    assert max(abs(ds))<32768
    fin=root/(tag+'-exact-grad-input.bin');fout=root/(tag+'-exact-grad-values.bin')
    if not fout.exists() or fout.stat().st_size!=8+8*(1+5*n):
        with fin.open('wb') as f:f.write(struct.pack('<i',1));f.write(ds.astype('<i4').tobytes())
        subprocess.run([grad_exe(),wordfile(m),fin,fout,'1'],cwd=root,env=environment(),check=True)
    buf=fout.read_bytes();assert struct.unpack('<2i',buf[:8])==(1,n)
    v=np.frombuffer(buf[8:],dtype='<i8')
    den=252 if m==9 else 1;t=fmpq(int(v[0]),den)
    raw=v[n+1:].reshape(n,4);g=[[fmpq(0) for j in range(4)] for i in range(m)];rho=[[fmpq(0) for j in range(4)] for i in range(m)]
    check=[fmpq(0)]*m
    for k,s in enumerate(I):
        hh=fmpz_mat([h[i] for i in s]);d=int(ds[k])
        A=[[(-1)**(i+j)*int(fmpz_mat([[hh[r,u] for u in range(4) if u!=j] for r in range(4) if r!=i]).det()) for j in range(4)] for i in range(4)]
        co=[sum(A[i][j]*c[s[i]] for i in range(4)) for j in range(4)]
        for i,lab in enumerate(s):
            wt=fmpq(int(raw[k,i]),60*den);check[lab]+=wt*d
            dwt=fmpq(int(v[1+k]),den)
            for j in range(4):rho[lab][j]+=wt*co[j];g[lab][j]+=dwt*A[i][j]
    assert all(x==t for x in check)
    assert all(sum(x*y for x,y in zip(row,z))==t*v for row,z,v in zip(rho,h,c))
    return t,g,rho
def exact_dets(h,k):
    m=len(h);tab=np.zeros(m**k,np.int32)
    for I in combinations(range(m),k):
        v=int(fmpz_mat([h[i] for i in I]).det())
        for p in permutations(range(k)):tab[edge_key([I[i] for i in p],m)]=sign(p)*v
    assert int(np.abs(tab).max())<32768
    return tab
def hard_basis(J):
    n=len(J.raw);d=n-4;free=sorted(J.vindex,key=J.vindex.get)
    K=Mat(n,d);comp=-J.A.solve(cols(J.sig,free))
    for j,i in enumerate(free):K[i,j]=1
    for r,i in enumerate(J.hard):
        for j in range(d):K[i,j]=comp[r,j]
    return K,free
def exact_raw(h,c,J,K,gfile,tag,nG):
    m=len(h);dim=K.ncols();U0=[]
    for i,j in J.raw:U0.append([F(int(j==k))-F(h[i][j])*J.n[i][k] for k in range(4)])
    Xone=Mat(4*m,len(J.raw))
    for r,(i,j) in enumerate(J.raw):
        for k in range(4):Xone[4*i+k,r]=U0[r][k]
    QX=Xone*K
    qx=[sum(h[j][a]*QX[4*i+a,k] for a in range(4)) for i in range(m) for j in range(m) for k in range(dim)]
    den=lcm(*[int(x.denominator) for x in qx]);flat=[int(x*den) for x in qx]
    assert max(map(abs,flat))<2**31
    ft=root/(tag+'-exact-frame.bin');vx=root/(tag+'-exact-graphs.bin')
    csz=dim*(dim-1)//2
    if not vx.is_file() or vx.stat().st_size!=8+8*nG*csz:
        with ft.open('wb') as f:
            f.write(struct.pack('<3i',m,dim,len(edges(m))))
            for a in (exact_dets(h,4),exact_dets([z+(q,) for z,q in zip(h,c)],5),flat,edges(m)):
                f.write(np.asarray(a,dtype='<i4').tobytes())
        subprocess.run([raw_exe(),ft,gfile,vx],cwd=root,env=environment(),check=True)
    buf=vx.read_bytes();assert struct.unpack('<2i',buf[:8])==(nG,csz)
    vals=np.frombuffer(buf[8:],dtype='<i8').reshape(nG,csz)
    return vals,den**2
def exact_geometry(J):
    n=len(J.raw);k=n-4;ab=list(combinations(range(k),2));order={t:i for i,t in enumerate(ab)}
    sig=[[J.sig[i,j] for i in range(4)] for j in range(n)]
    p4=list(combinations(range(4),2))
    two=[[tuple(u[a]*v[b]-u[b]*v[a] for a,b in p4) for v in sig] for u in sig]
    @cache
    def four(t):
        i,j,k,l=t;a=two[i][j];b=two[k][l]
        return a[0]*b[5]-a[1]*b[4]+a[2]*b[3]+a[3]*b[2]-a[4]*b[1]+a[5]*b[0]
    @cache
    def six(t):
        out=[]
        for i,j in combinations(range(6),2):
            a=J.vindex.get(t[i]);b=J.vindex.get(t[j])
            if a is None or b is None:continue
            v=four(tuple(t[q] for q in range(6) if q not in (i,j)))
            if v:out.append((order[a,b],(-1)**(i+j-1)*v))
        return out
    @cache
    def leg(i,k,a,b):return [(v,x,y) for v,(x,y) in J.leg(i,k,a,b).items()]
    one=fmpq(1);zero=fmpq(0)
    def measure(body):
        prod0=[((),one,zero)]
        for i,(k,a,b) in enumerate(body):
            l=leg(i,k,a,b)
            if l==[((),one,zero)]:continue
            prod0=[(t+w,x*u,y*u+x*v) for t,x,y in prod0 for w,u,v in l
                   if len(t)+len(w)<=6 and (len(t)+len(w)<=4 or x*u)]
            if not prod0:break
        base=zero;out={}
        for t,x,y in prod0:
            if len(t)==4:base+=y*four(t)
            if len(t)==6 and x:
                for j,v in six(t):out[j]=out.get(j,zero)+x*v
        return base*J.t,out
    return measure
def make_exact(h,c,tag,gp,nG):
    from B9_upper_firstjet import piv
    m=len(h);t,g,rho=square_data(h,c,tag,m)
    ix=piv(mat(h).transpose());ell=mat([h[i] for i in ix]).solve(mat([[c[i]] for i in ix])).entries()
    cr=[F(q)-sum(a*b for a,b in zip(z,ell)) for z,q in zip(h,c)]
    grad=[sum(z[a]*u for u,z in zip(cr,g)) for a in range(4)]
    J=Jet(h,c,t,grad);K,free=hard_basis(J)
    A=Mat(K.nrows(),K.nrows())
    for i,z in enumerate(h):
        p=J.p[i];axes=J.non[i];v=[t*d-a for d,a in zip(J.delta[i],rho[i])]
        for a,b in combinations(range(3),2):
            r=3-a-b;u=sign((r,a,b))*(-1)**p*v[axes[r]]/z[p]
            A[3*i+a,3*i+b]=u;A[3*i+b,3*i+a]=-u
    origin=K.transpose()*A*K;V,den=exact_raw(h,c,J,K,gp,tag,nG)
    d=K.ncols();ab=list(combinations(range(d),2))
    rhs=[J.L[i,j]-origin[i,j] for i,j in ab]
    hard=np.zeros((6,d),dtype=np.int64);shear=np.zeros((4,len(ab)),dtype=np.int64)
    for j,ix in enumerate(free):
        i,u=J.raw[ix]
        for v,(a,b) in enumerate(combinations(range(4),2)):hard[v,j]=-int(vol(h[i],u5[a][:4],u5[b][:4],u5[u][:4]))
    for j,(a,b) in enumerate(ab):
        i,u=J.raw[free[a]];o,v=J.raw[free[b]]
        if i==o:
            for k in range(4):shear[k,j]=int(vol(h[i],u5[k][:4],u5[u][:4],u5[v][:4]))
    cons=np.zeros((6*d+4,len(ab)),dtype=np.int64)
    for z,(a,b) in enumerate(ab):
        for i in range(6):cons[i*d+b,z]=hard[i,a];cons[i*d+a,z]=-hard[i,b]
    cons[-4:]=shear
    return J,[origin[i,j] for i,j in ab],V,den,cons,rhs
def exact_product(intleft,intright):
    return fmpz_mat(intleft)*fmpz_mat(intright)
def modmat(M):
    return np.array([[asmod(x) for x in row] for row in M.tolist()],dtype=np.int64)
def zrows(Q):
    d=lcm(*[int(x.denominator) for x in Q]);return [int(d*x) for x in Q]

