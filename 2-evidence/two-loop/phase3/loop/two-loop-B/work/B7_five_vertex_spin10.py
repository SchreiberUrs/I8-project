"""Compute the full five-vertex coefficient using the D5 spinor variety and the normal short exact sequence."""
from B7_five_soft_supported import *
def horiz(q,n):
    if n<0:return []
    return [(q[0]+n-sum(a),*(x+y for x,y in zip(q[1:],a))) for a in product(*(range(min(n,q[i]-q[i+1])+1) for i in range(4))) if sum(a)<=n]
def dual(q):return tuple(-x for x in reversed(q))
def spherical(q2):
    # BWB on OGr+(5,10), using doubled D*-weights. Spin9-fixed means harmonic
    # Sym^d of the ten-vector, by classical D5 -> B4 multiplicity-free branching.
    rho=(8,6,4,2,0);xx=[x+y for x,y in zip(q2,rho)]
    if len({abs(a) for a in xx})<5:return
    zz=sorted(map(abs,xx),reverse=True)
    if zz[1:]!=list(rho[1:]):return
    i=sum(u+v<0 for u,v in combinations(xx,2))
    return i,(zz[0]-8)//2
def terms(e,j,g,l):
    if l<0:return Counter()
    c=Counter()
    for t in range(e//2+1):
        q=(e-t,e-t,t,t,0)
        for p in horiz(q,5-e):
            for r in horiz(dual(p),l):
                q2=tuple(2*x+2*j+g-4 for x in dual(r));v=spherical(q2)
                if v:c[v]+=1
    return c
def run():
    src=R/'B7-five-soft-supported.json';b=json.loads(src.read_bytes())['all_vertex'];out=[]
    for h in (1,2,3):
        q=Counter()
        for r in b[str(h)]:q[r['degree'],r['normal'],r['ell_X']+r['ell_Y']]+=r['multiplicity']
        for (i,j,e),before in q.items():
            g=e-13;assert i==h-4-g
            a=terms(e,j,g,j);v=terms(e,j,g,j-1)
            # cohomology of 0 -> Sym^j W -> Sym^j D -> Sym^(j-1) D -> 0.
            ta=sum(x for (d,k),x in a.items() if d==i)
            from_prev=sum(x for (d,k),x in v.items() if d==i-1)
            out.append(dict(h=h,i=i,j=j,ell=e,before=before,upper=min(before,ta+from_prev),bundle=sorted([*k,x] for k,x in a.items()),quotient=sorted([*k,x] for k,x in v.items())))
        print(h,[(v['ell'],v['j'],v['before'],v['upper']) for v in out if v['h']==h],flush=True)
    p=R/'B7-five-vertex-spin10.json';p.write_text(json.dumps(dict(rows=out,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (src,Path(__file__))}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':run()
