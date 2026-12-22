"""Rank-three test of a volume-divisible sextic jet. Its missing tangent indices must form a two-form."""
from B9_sextic_transverse_recheck import *
from verify_six_wave_lift import action,operator_on_vector
from B9_sextic_angular_rows import primitive
def null(mat,n):
    r,k=fmpq_mat([[str(z) for z in row] for row in mat]).rref()
    piv=[next(i for i in range(n) if r[j,i]) for j in range(k)]
    ans=[]
    for a in range(n):
        if a in piv:continue
        v=[Q(j==a) for j in range(n)]
        for j,p in enumerate(piv):v[p]=-Q(str(r[j,a]))
        ans.append(v)
    return ans
def dot(v,w):return sum(x*y*s for x,y,s in zip(v,w,[1,1,1,-1,-1,-1]))
def metric_flag(seed):
    rng=Random(seed)
    a=[rng.randint(-6,6) for i in range(3)];d=sum(v*v for v in a)
    O=[[Q(int(i==j))-2*Q(a[i]*a[j],d) for j in range(3)] for i in range(3)]
    A=[[Q(rng.randint(-5,5)) for j in range(3)] for i in range(2)]
    L=[l+[sum(l[i]*O[i][j] for i in range(3)) for j in range(3)] for l in A]
    assert not any(dot(x,y) for x in L for y in L)
    ex=null([[x*y for x,y in zip(l,(1,1,1,-1,-1,-1))] for l in L],6)
    cub=[[Q(int(k==i)) for k in range(3)]+O[i] for i in range(3)]
    u=next(x for x in cub if fmpq_mat([[str(t) for t in q] for q in L+[x]]).rank()==3)
    v=next(x for x in ex if dot(u,x))
    v=[z/dot(u,v) for z in v];sv=dot(v,v)/2
    v=[z-sv*t for z,t in zip(v,u)]
    assert dot(u,v)==1 and dot(u,u)==dot(v,v)==0
    return L,u,v
def values(L,u,v,rec):
    Z=L+[u,v];t=rec['tableau'];q=3 if len(t[1])==3 else 4
    # q can equivalently be read from the first record's two three-columns.
    q=sum(map(len,t))//6
    def mi(rows,cols):
        return Q(str(fmpq_mat([[str(r[i]) for i in cols] for r in rows]).det()))
    M2={c:mi(L,c) for c in combinations(range(6),2)}
    U={c:mi(L+[u],c) for c in combinations(range(6),3)}
    V={c:mi(L+[v],c) for c in combinations(range(6),3)}
    M4={c:mi(Z,c) for c in combinations(range(6),4)}
    coeff=[Q(0)]*3
    for p in permutations(range(6)):
        s=sign(p)**(q+1);m3=[]
        for c in t:
            z=[p[j] for j in c];s*=sign(z);c=tuple(sorted(z))
            if len(c)==3:m3.append(c)
            else:s*=(M2 if len(c)==2 else M4)[c]
        i,j=m3
        for h,x in enumerate((U[i]*U[j],U[i]*V[j]+U[j]*V[i],V[i]*V[j])):
            coeff[h]+=s*x
    return coeff
def gl_moves(a,b):return [(1,((True,r+a),(False,r+b))) for r in (0,4,8,12)]
def vec0(v):
    x=operator_on_vector(gl_moves(2,1),v)
    return operator_on_vector(gl_moves(1,0)+[(k*-1,t) for k,t in gl_moves(3,2)],x)
def omega():
    beta={mask([0,5]):1,mask([1,4]):-1}
    return beta,vec0(beta)
def gendata(w):
    # Convert A_i, B_i to their duals by the Spin(7)-invariant symmetric bilinear J x epsilon.
    opp=(7,6,5,4,3,2,1,0)
    sg=(1,1,-1,-1,-1,-1,1,1)
    cre=[];ann=[]
    for k,c in w.items():
        a,b=(j for j in range(8) if k>>j&1)
        # The residual Witt metric contracts one index in each of the two residual rows.
        cre.extend([(c,((True,a),(True,8+b))),(-c,((True,b),(True,8+a)))])
        aa,bb=opp[a],opp[b];d=c*sg[a]*sg[b]
        ann.extend([(d,((False,aa),(False,8+bb))),(-d,((False,bb),(False,8+aa)))])
    return cre,ann
DOWN=[(1,((True,8+i),(False,i))) for i in range(8)]
def lower(v,d):
    if d==0:return v
    z=operator_on_vector(DOWN,v)
    if d==1:return {m:x/2 for m,x in z.items()}
    return {m:x/2 for m,x in operator_on_vector(DOWN,z).items()}
def reads(seed,source,comp):
    L,u,v=metric_flag(seed)
    rel=values(L,u,v,source)
    return rel
def main():
    src=W/'B9-sextic-transverse-recheck.json'
    s=json.loads(src.read_bytes());fib=s['fibres'];records=s['geometry']['order_one_polynomials']
    seeds=(245,619,999)
    vv=[]
    for seed in seeds:
        L,u,v=metric_flag(seed)
        vals={q:values(L,u,v,rec) for q,rec in records.items()}
        vv.append({q:list(map(str,p)) for q,p in vals.items()})
        print('kin',seed,[[bool(a) for a in k] for k in vals.values()],flush=True)
    results={}
    for k,c in fib.items():
        low=k=='4,2';q='3' if low else '4'
        vs=[{int(m):Q(x) for m,x in v.items()} for v in c['vectors']]
        # Evaluate extreme output degree only; it cannot mix the two opposite chiral flags.
        eq=[];by=[]
        for d in range(3):
            if not any(Q(t[q][d]) for t in vv):continue
            pool=[lower(v,d) for v in vs]
            for w,ww in zip(omega(),(pool,[vec0(v) for v in pool])):
                create,contract=gendata(w)
                eq.extend(constraints([contract if low else create],ww))
            by.append((d,len(exact_kernel(eq,len(vs)))))
        ker=exact_kernel(eq,len(vs))
        results[k]=dict(remaining=len(ker),by_row_weight=by,kernels=[{str(i):str(z) for i,z in t.items()} for t in ker])
        print(k,results[k],flush=True)
    f=W/'B9-sextic-three-normal.json'
    f.write_text(json.dumps(dict(kinematic_coefficients=vv,seeds=seeds,extreme_tests=results,
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,W/'B9-sextic-angular-rows.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(hashlib.sha256(f.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
