"""Crossed global five-plane Ward labels on the symplectic spinor-frame incidence."""
from five_plane_bott_shapes import *
from A0020_fourdim import parts,zc
from math import factorial
import numpy as np,subprocess
@cache
def exterior_std(c):
    v=[1]
    for k in c:
        s=(-1)**(k+1);v=[(v[i] if i<len(v) else 0)+(s*v[i-k] if i>=k else 0) for i in range(len(v)+k)]
    a=[];prev=0
    for x in v[:-1]:a.append(x-prev);prev=a[-1]
    assert v[-1]==a[-1];return a
def chars(n,subs,classes):
    def pack(v):return np.asarray(v,dtype='<i4').tobytes()
    blob=pack([n,len(subs)])+pack(subs)+pack([len(classes)])+b''.join(pack((len(c),*c)) for c in classes)
    z=subprocess.run([str(ROOT/'FivePlaneCharacters.exe')],input=blob,cwd=ROOT,capture_output=True,check=True).stdout
    assert int.from_bytes(z[:4],'little')==len(classes)
    X=np.frombuffer(z[4:],dtype='<i8').reshape((len(classes),len(subs)));return X
def run(save):
    src=ROOT/'five-plane-bott-shapes.json';raw=load(src)['rows'];out=[]
    for item in raw:
        n=item['n'];subs=sorted(set().union(*(allsub(tuple(a)) for a in item['dominant_shapes'])));idx={a:i for i,a in enumerate(subs)}
        C=[tuple(sorted(c,reverse=True)) for c in parts(n)];fac=factorial(n);X=chars(n,subs,C);identity=next(x for c,x in zip(C,X) if len(c)==n)
        assert all(t>=0 for t in identity) and np.all(np.abs(X)<=identity)
        for j in range(n):
            b=np.array([exterior_std(c)[j]*(fac//zc(c)) for c in C],dtype=object)@X.astype(object)
            assert all(v%fac==0 and v>=0 for v in b)
        cache0={}
        def mult(hw,j):
            if (hw,j) not in cache0:cache0[hw,j]=sum(int(X[i,idx[hw]])*exterior_std(c)[j]*(fac//zc(c)) for i,c in enumerate(C))//fac
            return cache0[hw,j]
        groups=defaultdict(Counter) if False else {}
        for beta,j,a,q,hw in item['terms']:
            hw=tuple(hw);beta=tuple(beta);groups.setdefault(beta,Counter())[q-j]+=mult(hw,j)
        labels=[]
        for beta,e in groups.items():
            inc=0
            for h in range(min(e),0):inc=e[h]-inc;assert inc>=0,(n,beta,h,inc)
            u=e[0]-inc;l=max(0,u-e[1]);assert u>=0
            if u:labels.append([list(beta),l,u,sorted(e.items())])
        print(n,len(labels),sum(v[1] for v in labels),sum(v[2] for v in labels),max(v[2] for v in labels),flush=True)
        out.append(dict(n=n,rows=labels,dimension_identity_max=int(identity.max()),classes=len(C)))
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'five_plane_bott_shapes.py',ROOT/'FivePlaneCharacters.cs',ROOT/'FivePlaneCharacters.exe')},rows=out)
    if save:(ROOT/'five-plane-labels.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
