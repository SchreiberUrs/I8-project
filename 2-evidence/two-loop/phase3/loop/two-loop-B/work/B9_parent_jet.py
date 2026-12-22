"""Physical ten-wave residual against one common positive first-height nonet, over a pivot field.
Stores the complete parent matrix separately from any membership verdict.
"""
from B9_affine_fits import *
from B9_mixed_jet import evaluate
from B9_trace_mixed import geometry,hard
from B9_trace_upper import bracket,U,Z,e,u5,legs,add,vec
from types import SimpleNamespace
from functools import cache

def profiles(h,c,n,seed):
    r=Random(seed);theta=hard(h);out=[]
    for i in range(10):
        if i not in (theta[0],theta[2]):out.append(tuple(legs(h,c,theta,i,False,choice=0)))
    for ix in range(n):
        odd=r.randrange(10);vertical=(ix%3==2)
        marks=r.sample([i for i in range(10) if i!=odd],2 if vertical else 3)
        data=[('C',e,Z) for _ in h]
        for i in marks:
            a=tuple(r.randrange(-2,3) for _ in range(4))
            data[i]=('C',a+(0,),Z)
        z=h[odd];p=next(i for i,v in enumerate(z) if v)
        if vertical:
            w=[0]*5;w[p]=Q(-c[odd],z[p])
            data[odd]=('X',e,tuple(w))
        else:
            a=[r.randrange(-2,3) for _ in range(4)]
            dot=sum(x*y for x,y in zip(a,z));xx=[x*z[p] for x in a];xx[p]-=dot
            data[odd]=('X',tuple(xx)+(0,),Z)
        out.append(tuple(data))
    return out
def physical(h,c,cases):
    from math import lcm
    rr=[];den=[]
    for row in cases:
        p=[];d=1;odd=None
        for i,(k,a,b) in enumerate(row):
            v=[Q(x+y) for x,y in zip(a,b)];fac=lcm(*[u.denominator for u in v])
            p.append(tuple(int(x*fac) for x in v));d*=fac
            if k=='X':odd=i
        den.append(d);rr.append(([z+(v,) for z,v in zip(h,c)],p,odd))
    return [x/n for x,n in zip(evaluate(rr),den)]
def custom(h,c,tag):
    m=len(h);f=SimpleNamespace(H=h,c=c)
    eq=np.zeros((m+4,4*m),dtype=np.int64)
    for i,row in enumerate(h):
        eq[i,4*i:4*i+4]=row;eq[m:,4*i:4*i+4]=np.eye(4,dtype=np.int64)
    K=null(nm(eq));n=K.shape[1];f.n=n;f.k=K
    X=np.einsum('ijt,kj->ikt',K.reshape(m,4,n),np.asarray(h))%P
    f.b=root/(tag+'-frame.bin')
    with f.b.open('wb') as stream:
        stream.write(struct.pack('<3i',m,n,len(edges(m))))
        for data in (dettab(h,4,m),dettab([z+(v,) for z,v in zip(h,c)],5,m),X,np.array(edges(m))):
            stream.write(np.asarray(data,dtype='<i4').tobytes())
    return f
def matrices(h,c,z,tag,gp,exe):
    f=custom(h,c,tag);o=Origin(h,c,z)
    J=Jet(h,[0]*len(h),o.t,[0]*4)
    J.delta=[tuple(y*t for y in n) for t,n in zip(c,J.n)]
    free=sorted(J.vindex,key=J.vindex.get);ix=[4*J.raw[i][0]+J.raw[i][1] for i in free]
    inv=np.array(nm(f.k[ix]).inv().tolist(),dtype=np.int64)
    a,b=np.triu_indices(f.n,1)
    vals=Frame.run(f,exe,gp,tag)
    V=np.zeros((len(vals),f.n,f.n),dtype=np.int64);V[:,a,b]=vals;V[:,b,a]=-vals
    V=inv.T@(V@inv%P)%P;L=o.spin(J)
    return J,L[a,b],V[:,a,b]
def geometric(J):
    n=len(J.raw);k=n-4;ab=np.triu_indices(k,1);order={(int(a),int(b)):j for j,(a,b) in enumerate(zip(*ab))}
    vecs=[[asmod(J.sig[i,j]) for i in range(4)] for j in range(n)]
    pair4=list(combinations(range(4),2))
    two=[[tuple((vecs[i][a]*vecs[j][b]-vecs[i][b]*vecs[j][a])%P for a,b in pair4) for j in range(n)] for i in range(n)]
    @cache
    def four(t):
        a,b,c,d=t;v=two[a][b];w=two[c][d]
        return (v[0]*w[5]-v[1]*w[4]+v[2]*w[3]+v[3]*w[2]-v[4]*w[1]+v[5]*w[0])%P
    @cache
    def six(t):
        v=[]
        for i,j in combinations(range(6),2):
            a=J.vindex.get(t[i]);b=J.vindex.get(t[j])
            if a is None or b is None:continue
            num=four(tuple(t[s] for s in range(6) if s not in (i,j)))
            if num:v.append((order[(a,b)],(-1)**(i+j-1)*num))
        return v
    @cache
    def leg(i,kind,a,b):
        return [(t,asmod(c),asmod(d)) for t,(c,d) in J.leg(i,kind,a,b).items()]
    def row(body):
        prod0=[((),1,0)]
        for i,(kind,a,b) in enumerate(body):
            l=leg(i,kind,a,b)
            if l==[((),1,0)]:continue
            prod0=[(t+w,x*u%P,(y*u+x*v)%P) for t,x,y in prod0 for w,u,v in l
                   if len(t)+len(w)<=6 and (len(t)+len(w)<=4 or x*u)]
            if not prod0:break
        base=0;w=np.zeros(len(order),dtype=np.int64)
        for t,x,y in prod0:
            if len(t)==4:base+=y*four(t)
            if len(t)==6 and x:
                for j,v in six(t):w[j]+=x*v
        return base*asmod(J.t)%P,w%P
    return row
def main():
    seed=int(sys.argv[1]);n=int(sys.argv[2]);label=int(sys.argv[3]) if len(sys.argv)>3 else 0
    h=geometry(seed);c=[0]*len(h);c[4+label]=1;c[9]=-1
    H=[(v+(0,),vec(e,t)) for v,t in zip(h,c)]
    cases=profiles(h,c,n,3000+seed+13*label)
    tag=f'B9-parent-{seed}-{n}-{label}';ref=W/'B9-raw-9-2600-0.json';G=json.loads(ref.read_bytes())['graphs']
    gp=save_graphs(G,tag);exe=binary();physfile=W/(tag+'-physical.json')
    if physfile.exists():src=[Q(x) for x in json.loads(physfile.read_bytes())['mixed']]
    else:
        src=physical(h,c,cases)
        physfile.write_text(json.dumps(dict(seed=seed,h=h,c=c,mixed=list(map(str,src)),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
            (Path(__file__),W/'B9_mixed_jet.py',W/'B9_trace_upper.py')}),separators=(',',':'))+'\n')
    print('physical rows',len(src),'trace control',str(sum(src[:8])),flush=True)
    kids=[];which=list(combinations(range(10),2))
    for a,b in which:
        rest=[i for i in range(10) if i not in (a,b)]
        kids.append(([tuple(x+y for x,y in zip(h[a],h[b]))]+[h[i] for i in rest],[c[a]+c[b]]+[c[i] for i in rest],rest))
    zs=gradients(9,[d[0] for d in kids],tag)
    M=np.zeros((len(src),len(G)),dtype=np.int64);aff=np.zeros(len(src),dtype=np.int64);now=monotonic()
    for (a,b),(hh,cc,rest),z in zip(which,kids,zs):
        J,L,Phi=matrices(hh,cc,z,tag+f'-{a}-{b}',gp,exe);read=geometric(J)
        base=np.zeros(len(src),dtype=np.int64);weights=np.zeros((len(src),len(L)),dtype=np.int64)
        merged=cache(lambda u,v:bracket(H[a],u,H[b],v))
        for i,case in enumerate(cases):
            merge=merged(case[a],case[b])
            if not (any(merge[1]) or any(merge[2])):continue
            base[i],weights[i]=read((merge,)+tuple(case[r] for r in rest))
        aff=(aff+base+weights@L)%P;M=(M+weights@Phi.T)%P
        if b==9:print('completed pairs through',a,round(monotonic()-now,1),flush=True)
    out=W/(tag+'.npz');np.savez_compressed(out,matrix=M.astype(np.uint16),affine=aff.astype(np.uint16),rhs=np.array([10*asmod(v)%P for v in src],dtype=np.uint16))
    print('matrix',sha256(out.read_bytes()).hexdigest(),'raw rank',nm(M).rank(),flush=True)
    p=W/'B9-affine-fit-9-14.json'
    if p.exists():
        data=json.loads(p.read_bytes());y=(np.array([10*asmod(v) for v in src])-aff-M@data['particular'])%P
        A=M@np.array(data['kernel'],dtype=np.int64).T%P
        print('trace totals, control',sum(y[:8])%P,np.max(np.sum(A[:8],axis=0)%P),'ranks',nm(A).rank(),nm(np.column_stack((A,y))).rank(),flush=True)
if __name__=='__main__':main()
