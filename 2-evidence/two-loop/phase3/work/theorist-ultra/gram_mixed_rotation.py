"""Three distinct residual labels in the cubic angular identity on the unique three-plane Gram symbol."""
from gram_symplectic_bound import *
from math import prod
from flint import nmod_mat
from itertools import combinations_with_replacement,permutations
from random import Random
import numpy as np
def exps(s,d=5):
    if d==1:return [(s,)]
    return [(j,*e) for j in range(s+1) for e in exps(s-j,d-1)]
def polynomial(s,P):
    zero=(0,)*5;basis=exps(s);pos={e:i for i,e in enumerate(basis)}
    def product0(g,h):
        t=Counter()
        for a,x in g.items():
            for b,y in h.items():t[tuple(u+v for u,v in zip(a,b))]+=x*y
        return {a:t[a]%P for a in t if t[a]%P}
    def power(a,j):
        t={zero:1}
        for i in range(j):t=product0(t,a)
        return t
    unit=[tuple(int(i==j) for j in range(5)) for i in range(5)]
    A={(1,1,0,0,0):1,(0,0,2,0,0):1};B={(0,0,0,1,1):1};inds={};rows=[]
    for p,q in harmonic(s):
        k=(s-p-abs(q))//2;rad=Counter();coef=1
        for j in range(k+1):
            t=product0(power(A,j),power(B,k-j))
            for e,v in t.items():rad[e]+=coef*v
            coef=-coef*4*(k-j)*(abs(q)+k-j)*pow(2*(j+1)*(2*p+2*j+3),-1,P)%P
        rad=product0(rad,power({unit[3 if q>=0 else 4]:1},abs(q)))
        v=power({unit[0]:1},p)
        for z in range(2*p+1):
            inds[p,q,z]=len(rows);row=np.zeros(len(basis),np.int64)
            for e,xx in product0(v,rad).items():row[pos[e]]=xx
            rows.append(row);t=Counter()
            for e,val in v.items():
                for fr,to,c in ((0,2,2),(2,1,-1)):
                    if e[fr]:
                        a=list(e);a[fr]-=1;a[to]+=1;t[tuple(a)]+=c*e[fr]*val
            v={e:v0%P for e,v0 in t.items() if v0%P}
    M=np.stack(rows);assert len(M)==sp4dim(s,s) and nmod_mat(M.tolist(),P).rank()==len(M)
    # Check harmonicity in complex torus coordinates of the orthogonal five-vector.
    for r in M:
        t=Counter()
        for e,u in zip(basis,r):
            for i,j,d in ((0,1,4),(2,2,1),(3,4,4)):
                if e[i] and e[j]-(i==j)>0:
                    vv=list(e);vv[i]-=1;vv[j]-=1;t[tuple(vv)]+=int(u)*d*e[i]*(e[j]-(i==j))
        assert all(v%P==0 for v in t.values())
    return basis,M,inds
def couple(s,ell,inds,P):
    rows=[]
    for p,q in harmonic(s):
        for r,j in harmonic(s):
            if j!=-q or not abs(p-r)<=ell<=p+r:continue
            h=p+r-ell;z=1;entry=[]
            for i in range(h+1):
                entry.append((inds[p,q,i],inds[r,-q,h-i],z))
                if i<h:z=-z*(h-i)*(2*r-h+i+1)*pow((i+1)*(2*p-i),-1,P)%P
            rows.append(entry)
    return rows
def run(save,P=65521):
    src=ROOT/'gram-symplectic-bound.json';raw=load(src)['rows'];out=[]
    ii=next(a for a in range(2,P) if a*a%P==P-1)
    for ar in raw:
        n=ar['n'];s=n-4;basis,M,inds=polynomial(s,P);bot=exps(s-3);bmap={a:i for i,a in enumerate(bot)}
        triples=list(combinations_with_replacement(range(5),3));Tidx=np.array([triples.index(tuple(sorted(a))) for a in product(range(5),repeat=3)],int)
        D=np.zeros((len(triples),len(bot),len(M)),np.int64)
        for i,tri in enumerate(triples):
            for j,e in enumerate(basis):
                v=list(e);t=1
                for u in tri:t*=v[u];v[u]-=1
                if t:D[i,bmap[tuple(v)]]+=t*M[:,j]
        def at(x):
            val=np.array([prod(pow(int(a),b,P) for a,b in zip(x,e))%P for e in bot],np.int64)
            return (val@D%P)[Tidx]
        def complex0(v):return np.array([v[0]+ii*v[1],v[0]-ii*v[1],v[2],v[3]+ii*v[4],v[3]-ii*v[4]],np.int64)%P
        rows=[]
        for axis,ells in ((2,[0]),(3,list(range(2,2*s+1,2)))):
            rng=Random(784324+n+axis);w=np.eye(5,dtype=np.int64)[axis]
            cs={l:couple(s,l,inds,P) for l in ells};cnt={l:len(z) for l,z in cs.items()}
            xs={l:np.array([(i,a,b,c) for i,z in enumerate(row) for a,b,c in z],np.int64).T for l,row in cs.items()}
            rank={};R={l:[] for l in ells};snap=[]
            for j in range(3*max(cnt.values())+20):
                x=complex0([rng.randrange(1,P) for _ in range(5)]);y=complex0([rng.randrange(1,P) for _ in range(5)])
                mats=[]
                for i in range(3):
                    U=np.array([rng.randrange(1,P) for _ in range(5)],np.int64);U[axis]=0
                    V=np.array([rng.randrange(1,P) for _ in range(5)],np.int64);V[axis]=0
                    if rng.randrange(2):U=w;sg=1
                    else:sg=-1
                    mats.append((complex0(U),complex0(V),sg))
                X=at(x);Y=at(y);A=[];B=[];sign=[]
                for bits in product((0,1),repeat=3):
                    def co(flip):
                        a,b,c=[z[k^flip] for z,k in zip(mats,bits)]
                        return (a[:,None,None]*b[None,:,None]%P*c[None,None,:]%P).reshape(-1)
                    A.append(co(0));B.append(co(1));sign.append(prod(z[2]**i for z,i in zip(mats,bits)))
                aa=np.array(A)@X%P;bb=np.array(B)@Y%P
                for l in ells:
                    col,a,b,c=xs[l];v=(np.array(sign)@(aa[:,a]*bb[:,b]%P)%P)*c%P;f=np.zeros(cnt[l],np.int64);np.add.at(f,col,v);R[l].append((f%P).tolist())
                if (j+1)%12==0:
                    rank={l:int(nmod_mat(rr,P).rank()) for l,rr in R.items()};snap.append([j+1,rank.copy()])
                    if all(rank[l]==cnt[l] for l in ells):break
            for l,rr in R.items():
                h=int(nmod_mat(rr,P).rank());rows.append([l,cnt[l],h,cnt[l]-h,len(rr)])
            print(n,axis,rows[-len(ells):],flush=True)
        out.append(dict(n=n,rows=rows))
    z=dict(prime=P,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'gram_symplectic_bound.py')},rows=out)
    if save:(ROOT/('gram-mixed-rotation-'+str(P)+'.json')).write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv,next((int(a) for a in sys.argv if a.isdecimal()),65521))
