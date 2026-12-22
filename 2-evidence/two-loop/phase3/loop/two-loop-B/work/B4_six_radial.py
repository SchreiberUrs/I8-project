"""Three-plane and disconnected constraints on possible six-leg Gram boundary data."""
from B4_six_three_plane import *
import geometric_radial_jet as J

def plus_action():
    pairs=[(a,b,int(T[1,a,b])) for a,b in combinations(range(8),2) if T[1,a,b]]
    C=np.zeros((8,8),dtype=np.int64)
    for i,(a,b,t) in enumerate(pairs):
        C[a,i]=C[a,i+4]=1;C[b,i]=I*t;C[b,i+4]=-I*t
    r,_,_=M.rr(np.column_stack((C,np.eye(8,dtype=np.int64))),P)
    D=r[:,8:]
    U=D@T[1]@T[2]@C%P
    assert np.all(np.count_nonzero(U,axis=0)==1)
    return {int(j):(int(i),int(U[i,j])) for i,j in zip(*np.nonzero(U))}

def even(v,u):
    q=Counter(v)
    for k,c in v.items():
        dest=[]
        for j in range(16):
            if k>>j&1:
                i,w=u[j%8];dest.append(i+j//8*8);c=c*w%P
        s=(-1)**sum(a>b for a,b in combinations(dest,2))
        q[sum(1<<a for a in dest)]+=s*c
    return {k:int(x)%P for k,x in q.items() if x%P}

def even_fibre(recs):
    u=plus_action()
    waves=[];blocks=[];col=0
    for r in recs:
        a,b=r['a'],r['b'];k=a-b;nr=len(r['tableaux'])
        vs=[even(v,u) for v in highest(a,b)]
        _,sel,_=M.rr(matrix(vs),P)
        assert len(sel)==sum(spherical(a,b,l) for l in (0,2,4,6,8))
        for i in sel:
            v=vs[i];blocks.append((r,len(waves),col));col+=nr
            for j in range(k+1):
                waves.append({m:z*pow(comb(k,j),-1,P)%P for m,z in v.items()})
                v={m:z*pow(j+1,-1,P)%P for m,z in linear_image(v,DOWN).items()}
            assert not v
    return waves,blocks,col

def high_test(waves,small,G,d):
    def g(v):return linear_image(v,G)
    imgs=[]
    for v in waves:
        w=g(v)
        for j in range(1,d+1):
            z=Counter(g(g(w)));z.subtract({m:4*j*j*c for m,c in w.items()})
            w={m:i%P for m,i in z.items() if i%P}
        imgs.append(w)
    mat=matrix(imgs);gs=mat@small%P
    out=kernels(gs.T).T@mat%P
    return out[M.rr(out,P)[2]]

def poljets(r,data,d):
    a,da,u4=data;n,b=r['n'],r['b'];k=r['a']-b
    t=np.arange(k+1,dtype=np.int64)[:,None]
    w={2:a[0][None,:],3:(a[1][None,:]+t*a[2][None,:])%P,4:u4[None,:]}
    dw={2:da[0][None,:],3:(da[1][None,:]+t*da[2][None,:])%P}
    q=[[] for _ in range(d+1)];inv=M.vander(k,P)
    for tab in r['tableaux']:
        cols=tuple(map(tuple,tab));jet=[F.sym_table(cols,n)[None,:].astype(np.int64)]+[0]*d
        for v in cols:
            h=len(v);m=F.maps[v];r0=w[h][:,m];r1=dw[h][:,m] if h in dw else 0
            jet=[jet[0]*r0%P]+[(jet[j]*r0+jet[j-1]*r1)%P for j in range(1,d+1)]
        for j in range(d+1):
            z=sum((comb(b,i)*pow(int(a[3]),b-i,P)*pow(int(da[3]),i,P)%P)*jet[j-i] for i in range(min(j,b)+1))
            vs=z.sum(axis=1)%P
            if k and len(vs)==1:vs=np.repeat(vs,k+1)
            q[j].append(inv@vs%P)
    return [np.array(v).T for v in q]

def evaluate(recs,blocks,n,tests,frames):
    mats=[[] for _ in tests]
    for f in frames:
        data=J.jetdata(f,P);pol={(r['a'],r['b']):poljets(r,data,len(tests)-1) for r in recs}
        for j,test in enumerate(tests):
            mat=np.zeros((len(test),n),dtype=np.int64)
            for r,row,col in blocks:
                z=pol[r['a'],r['b']][j]
                mat[:,col:col+z.shape[1]]=test[:,row:row+len(z)]@z%P
            mats[j].append(mat)
    return [np.vstack(ms) for ms in mats]

def setup():
    recs=[r for r in json.loads((ROOT/'five-final-injection.json').read_bytes())['records'] if r['j']==0]
    waves,blocks,n=even_fibre(recs)
    X,G=spinops();small=kernels(matrix([linear_image(v,X) for v in waves]))
    assert small.shape[1]==30 and n==225
    return recs,waves,blocks,n,small,G

def main():
    recs,waves,blocks,n,small,G=setup()
    tests=[high_test(waves,small,G,d) for d in range(4)]
    print("even total",n,"fibre",len(waves),"test fibre",list(map(len,tests)),flush=True)
    frames=json.loads((ROOT/'four-flag-trace-certificate.json').read_bytes())['fixtures']
    mats=evaluate(recs,blocks,n,tests,frames)
    for i in range(len(mats)):
        A=np.vstack(mats[:i+1]);_,cols,rows=M.rr(A,P)
        print("order",i,"rank",len(cols),"high remain",n-96-len(cols),flush=True)
if __name__=='__main__':main()
