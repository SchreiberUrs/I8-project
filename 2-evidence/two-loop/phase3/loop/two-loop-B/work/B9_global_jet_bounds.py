"""Homogeneous tilt bound, including an independent characteristic-zero seven-leg hard test."""
from B9_raw_jet import *
from B9_rank4_normal import ker
from B9_upper_firstjet import mat
from fractions import Fraction as F
def small():
    ref=W/'B9-raw-7-300-0.json';gs=json.loads(ref.read_bytes())['graphs']
    out=[];mins=[]
    for seed in [391,395]:
        r=Random(seed);n=7
        h=[tuple(r.randrange(-2,3) for j in range(4)) for i in range(n-1)]
        h.append(tuple(-sum(t) for t in zip(*h)));c=[r.randrange(-2,3) for _ in range(n-1)];c.append(-sum(c))
        A=np.zeros((n+4,n*4),dtype=np.int64)
        for i,z in enumerate(h):
            A[i,4*i:4*i+4]=z;A[n:,4*i:4*i+4]=np.eye(4,dtype=np.int64)
        K=ker(mat(A.tolist()));coeff=mat([[r.randrange(-5,6)] for _ in range(K.ncols())])
        yy=(K*coeff).entries();den=1
        from math import lcm
        for u in yy:den=lcm(den,int(u.denominator))
        Y=np.array([int(u*den) for u in yy],dtype=object).reshape(n,4)
        X=np.array([[z[1],-z[0],0,0] for z in h],dtype=object)
        assert not any(sum(X).tolist()) and not any(sum(Y).tolist())
        dot=np.stack((X@np.array(h,dtype=object).T,Y@np.array(h,dtype=object).T))
        E4={};E5={}
        for d,arr,T in ((4,h,E4),(5,[z+(v,) for z,v in zip(h,c)],E5)):
            for I in combinations(range(7),d):
                w=int(fmpz_mat([arr[i] for i in I]).det())
                for p in permutations(range(d)):T[tuple(I[j] for j in p)]=sign(p)*w
        tot=[0,0]
        for p in permutations(range(7)):
            u=E5[p[:5]]
            if not u:continue
            for j,g in enumerate(gs):
                v=u
                for e in g[:-4]:v*=E4[tuple(p[i] for i in edges(7)[e])]
                a,b,c0,d=[p[i] for i in g[-4:]]
                v*=dot[0,a,b]*dot[1,c0,d]-dot[1,a,b]*dot[0,c0,d]
                tot[j]+=v
        out.append(list(map(int,tot)))
    D=int(fmpz_mat(out).det());assert D!=0
    return dict(integer_rows=out,det=str(D),graphs=gs,seeds=[391,395])
def main():
    z=[]
    for m,k,q in [(7,2,3),(9,2,5),(10,3,5)]:
        a=count(m,k,q)[1];b=count(m,k,q,highest=(q+1,q,q,q))[0]
        item=dict(m=m,k=k,q=q,height=a['odd_koszul_terms'],replacing_height_with_vector=b['odd_koszul_terms'],
            tilt_kernel=a['virtual']-b['virtual'])
        print(item,flush=True);z.append(item)
    assert [x['tilt_kernel'] for x in z]==[2,463,3653]
    s=small();print(s,flush=True)
    paths=[Path(__file__),W/'B9_positive_jet_space.py',W/'B9_raw_jet.py',W/'B9-raw-7-300-0.json',W/'B9-raw-9-2600-0.json']
    f=W/'B9-global-jet-bounds.json';f.write_text(json.dumps(dict(bounds=z,seven=s,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in paths}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
