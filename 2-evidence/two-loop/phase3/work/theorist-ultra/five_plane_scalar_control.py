"""Independent scalar five-plane control using only null momenta, Mandelstam variables and crossed Gram graphs."""
from scalar_ogr_sampling import *
from five_plane_labels import parts,zc
from flint import nmod_mat
from math import factorial
def unconstrained(n):
    v=0
    for c in parts(n):
        t=[0]+[sum(k for k in c if j%k==0) for j in range(1,13)];h=[1]
        for j in range(1,7):
            a=sum(((t[i]**2+t[2*i])//2-2*t[i])*h[j-i] for i in range(1,j+1));assert a%j==0;h.append(a//j)
        v+=factorial(n)//zc(c)*h[6]
    assert v%factorial(n)==0;return v//factorial(n)
def run(save):
    from random import Random
    rr=Random(209505);ans=[];menu=graphs();src=ROOT/'five-plane-reduced-labels.json';expected=json.loads(src.read_bytes())['rows']
    G=np.eye(5,dtype=np.int64);G[0,0]=G[1,1]=0;G[0,1]=G[1,0]=1
    def point():
        x=np.array([rr.randrange(-15,16) for _ in range(3)],np.int64);t=rr.randrange(1,20)
        return t*np.array([1,(-int(x@x)*pow(2,-1,P))%P,*x],np.int64)%P
    for n in range(4,10):
        target=unconstrained(n)-int(n>=7);assert target==expected[n-4]['rows'][0][2];rows=[];witness=[]
        for rep in range(120):
            hard=np.stack([point() for j in range(n-2)]);s=hard.sum(axis=0)%P;a=point();den=int(2*s@G@a)%P
            if not den:continue
            a=a*((-int(s@G@s)*pow(den,-1,P))%P)%P;H=np.vstack((hard,a,(-s-a)%P));M=H@G@H.T%P
            assert not np.any(M.diagonal()) and not np.any(M.sum(axis=0)%P)
            if not regular(M):continue
            v=[hom(M,z) for z in menu];rank=int(nmod_mat(rows+[v],P).rank())
            if rank>len(rows):rows.append(v);witness.append(H.tolist())
            if len(rows)==target:break
        assert len(rows)==target;ans.append(dict(n=n,unrestricted=unconstrained(n),rank=target,witnesses=witness));print(n,target,flush=True)
    z=dict(prime=P,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'scalar_ogr_sampling.py')},rows=ans)
    if save:(ROOT/'five-plane-scalar-control.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
