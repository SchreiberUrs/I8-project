"""A positive tilt-covariant polynomial affine origin for the first height of a given scalar."""
from B9_raw_jet import *
from B9_upper_firstjet import Jet
from B9_four_scalar_jet import terms
from fractions import Fraction as Q
from math import gcd
def asmod(x,p=P):
    a=int(x.numerator);b=int(x.denominator)
    return a*pow(b,-1,p)%p
def perp(H,I):
    a=np.array([H[z] for z in I],dtype=object)
    return np.asarray([[(-1)**(j+k)*int(fmpz_mat(np.delete(np.delete(a,j,axis=0),k,axis=1).tolist()).det())%P for k in range(4)] for j in range(4)],dtype=np.int64)
def executable():
    dst=root/'B9AffineScalar.exe';code=W/'B9AffineScalar.cs'
    if not dst.exists() or dst.stat().st_mtime<code.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/optimize+','/out:'+str(dst),str(code)],cwd=root,env=environment(),check=True)
    return dst
def wordfile(m):
    dst=root/f'B9-affine-words-{m}.bin'
    if dst.exists():return dst
    table=terms(m);I=np.array(edges(m),dtype=np.int64);deg=table[0][1].shape[1];count0=sum(len(ix) for _,ix,_ in table)
    fmt=np.dtype([('coeff','<i4'),('edges','u1',(deg,)),('rec','u1',(deg,4))])
    with dst.with_suffix('.part').open('wb') as f:
        f.write(struct.pack('<3i',count0,deg,len(I)))
        for coef,ix,freq in table:
            for j in range(0,len(ix),8192):
                ind=ix[j:j+8192];k=len(ind);piece=np.empty(k,dtype=fmt);rr=np.arange(k)[:,None,None]
                labels=I[ind];dv=np.zeros((k,m),dtype=np.int16);np.add.at(dv,(rr,labels),1)
                de=dv[rr,labels];assert np.all(60%de==0)
                piece['coeff']=coef*freq[j:j+8192];piece['edges']=ind;piece['rec']=60//de;f.write(piece.tobytes())
    dst.with_suffix('.part').replace(dst);return dst
def gradients(m,hs,tag):
    exe=executable();words=wordfile(m);I=edges(m);nq=len(I)
    ds=np.array([[int(fmpz_mat([h[i] for i in s]).det())%P for s in I] for h in hs],dtype=np.int32)
    fin=root/f'B9-af-{m}-{tag}-in.bin';fout=root/f'B9-af-{m}-{tag}-out.bin'
    with fin.open('wb') as f:f.write(struct.pack('<i',len(hs)));f.write(ds.astype('<i4').tobytes())
    subprocess.run([exe,words,fin,fout,str(P)],cwd=root,env=environment(),check=True)
    buf=fout.read_bytes();assert struct.unpack('<2i',buf[:8])==(len(hs),nq)
    vals=np.frombuffer(buf[8:],dtype='<i4').astype(np.int64).reshape(len(hs),1+5*nq)
    den=252 if m==9 else 1;vals=vals*pow(den,-1,P)%P
    return [(ds[i].astype(np.int64),int(row[0]),row[1:nq+1],row[nq+1:].reshape(nq,4)*pow(60,-1,P)%P) for i,row in enumerate(vals)]
class Origin:
    def __init__(self,h,c,record):
        self.h=h;self.c=c
        d,t,G,T=record;self.t=t;n=len(h);I=np.array(edges(n));A=np.array([perp(h,row) for row in I]);C=np.asarray(c)
        actual=np.einsum('sij,skj->sik',A,np.array(h)[I])%P
        assert np.array_equal(actual%P,(d[:,None,None]*np.eye(4,dtype=np.int64))%P)
        ellnum=np.einsum('siv,si->sv',A,C[I])%P
        row=np.zeros((n,4),dtype=np.int64);test=np.zeros(n,np.int64);dh=np.zeros((n,4),np.int64)
        for j in range(4):
            np.add.at(row,I[:,j],T[:,j,None]*ellnum);np.add.at(test,I[:,j],T[:,j]*d)
            np.add.at(dh,I[:,j],G[:,None]*A[:,j])
        assert np.all(test%P==t)
        assert np.all(np.einsum('iv,iv->i',row,np.array(h))%P==C*t%P)
        self.rho=row%P;self.gradient=dh%P
    def spin(self,J):
        # Free coordinates on the hard sum kernel are obtained from a regular direct complement.
        # The reverse input convention uses tau(n,x,y) = vol^*(n,x,y,n_h) up to the recorded pivot sign.
        H=self.h;m=len(H);n=3*m;k=n-4;free=sorted(J.vindex,key=J.vindex.get);hard=J.hard
        A=np.array([[asmod(J.sig[i,j]) for j in range(n)] for i in range(4)],dtype=np.int64)
        K=np.zeros((n,k),np.int64);K[free]=np.eye(k,dtype=np.int64)
        K[hard]=np.array((-(nm(A[:,hard]).inv()*nm(A[:,free]))).tolist(),dtype=np.int64)
        T=np.zeros((n,n),dtype=np.int64)
        v=(self.t*np.array([[asmod(v) for v in row] for row in J.delta])-self.rho)%P
        for i,z in enumerate(H):
            p=J.p[i];axes=J.non[i];assert sum(x*int(a) for x,a in zip(z,v[i]))%P==0
            for jj,kk in combinations(range(3),2):
                rr=3-jj-kk
                # 2-form evaluates on the two null covector generators via the complement coordinate rr.
                value=sign((rr,jj,kk))*(-1)**p*int(v[i,axes[rr]])*pow(z[p],-1,P)%P
                T[3*i+jj,3*i+kk]=value;T[3*i+kk,3*i+jj]=-value
        return K.T@T@K%P
    def jet(self):
        h=self.h;c=self.c
        # Use the identical global-tilt pivot as Jet. No table of primitive entries is supplied here.
        from B9_upper_firstjet import mat,piv
        ix=piv(mat(h).transpose());r=nm(np.array(h)[ix]).inv()*nm(np.array(c)[ix,None])
        cr=(np.array(c)-np.array(h)@np.array(r.entries(),dtype=np.int64))%P
        grad=cr@self.gradient%P
        return Jet(h,c,self.t,list(map(int,grad)))
def main():
    from B9_four_scalar_jet import integer_scalar
    m=9;now=monotonic()
    # Bounded small determinants also permit the independent exact scalar and gradient evaluator.
    from B9_trace_mixed import geometry
    h=geometry(53);h=[tuple(a+b for a,b in zip(h[0],h[1]))]+h[2:]
    ds=gradients(m,[h],'check');c=list(range(-4,5));origin=Origin(h,c,ds[0]);J=origin.jet();O=origin.spin(J)
    t,dh=integer_scalar(tuple(h))
    assert origin.t==asmod(t) and origin.gradient.tolist()==[[asmod(v) for v in z] for z in dh]
    x=np.array([3,-2,4,1]);o=Origin(h,(np.array(h)@x).tolist(),ds[0]);jj=o.jet()
    assert not o.spin(jj).any()
    print('scalar',str(t),'rank of affine origin on kernel',nm(O).rank(),'sec',round(monotonic()-now,1),flush=True)
if __name__=='__main__':main()
