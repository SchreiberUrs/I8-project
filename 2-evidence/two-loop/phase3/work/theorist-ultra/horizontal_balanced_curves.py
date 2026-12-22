"""Covering rational curves with trivial residual orthogonal bundle and balanced momentum syzygy bundle."""
from flag_ogr_sampling import *
from time import monotonic
def conv(a,b):return np.convolve(a,b)%P
def run(save):
    rows=[]
    for n,m in ((7,1),(8,1),(9,5)):
        # Two orthogonal null conics with signed metric (+,+,-) in disjoint triples.
        s=n-4;d=4*m;assert 3*d%s==0;k=3*d//s-1;done=False
        sign=(1,1,-1,1,1,-1)+(1,)*(n-6)
        for step in range(20):
            rng=random.Random(698565+n*289+step)
            A=np.zeros((2,2*m+1,n),np.int64);aux=[]
            for j in range(2):
                a=np.array([rng.randint(-15,15) for i in range(m+1)],np.int64);b=np.array([rng.randint(-15,15) for i in range(m+1)],np.int64)
                # Two binary forms are coprime iff their homogeneous Sylvester matrix is nonsingular.
                syl=np.zeros((2*m,2*m),np.int64)
                for i in range(m):syl[i,i:i+m+1]=a;syl[i+m,i:i+m+1]=b
                if nmod_mat(syl.tolist(),P).rank()!=2*m:break
                x=conv(a,a);y=conv(b,b);z=2*conv(a,b)%P;A[j,:,3*j:3*j+3]=np.stack([x-y,z,x+y]).T%P;aux.append([a.tolist(),b.tolist()])
            if len(aux)!=2:continue
            rotations=[]
            for _ in range(12*n):
                i,j=rng.sample(range(n),2);p=rng.choice([1,2,3]);q=rng.choice([4,5,6,7]);t=p*pow(q,-1,P)%P;eps=sign[i]*sign[j]
                den=pow((1+eps*t*t)%P,-1,P);c=(1-eps*t*t)*den%P;u=2*t*den%P
                a=A[:,:,i].copy();b=A[:,:,j].copy();A[:,:,i]=(c*a+u*b)%P;A[:,:,j]=(-eps*u*a+c*b)%P;rotations.append([i,j,p,q])
            pol=np.stack([np.stack([sign[i]*conv(A[l,:,i],A[r,:,i]) for i in range(n)]).T for l,r in ((0,0),(0,1),(1,1))])%P
            assert not np.any(pol.sum(axis=2)%P)
            # E = C^n / <1>; the first n-1 coordinate columns give a basis of this quotient.
            V=np.zeros((3*(d+k+1),(n-1)*(k+1)),np.int64)
            for a in range(3):
                for i in range(n-1):
                    for j in range(k+1):
                        o=a*(d+k+1)+j;V[o:o+d+1,i*(k+1)+j]=pol[a,:,i]
            assert V.shape[0]==V.shape[1];det=int(nmod_mat(V.tolist(),P).det())
            if not det:continue
            rows.append(dict(n=n,degree_each_conic=m,plucker_degree=d,syzygy_summand_degree=-(k+1),matrix_size=len(V),determinant_mod_prime=det,sign=sign,conic_binary_pairs=aux,rotations=rotations))
            print(n,d,k+1,len(V),det,flush=True);done=True;break
        if not done:print('no invertible example',n,flush=True)
    z=dict(prime=P,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'flag_ogr_sampling.py')},rows=rows)
    if save:(ROOT/'horizontal-balanced-curves.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
