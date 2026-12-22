"""Matched degree-two flag quotient for the full external ordinary CJS trivalent cut."""
from cut_cycle_ward import F,combinations,HERE,add,neg,dot,lift,contraction,wedge,normal_linear,kernel,rows_for,sha256,Path,json,sys
from holomorphic_cut_socle import echelon
def normal_form(cols,vs):
    assert all(F(x).denominator==1 for c in cols for x in c)
    red=sorted(echelon([tuple(map(int,c)) for c in cols]).items())
    out=[]
    for v in vs:
        v=list(map(F,v))
        for j,r in red:
            c=v[j]/r[j]
            if c:v=[a-c*b for a,b in zip(v,r)]
        out.append(v)
    return out,len(red)
def compute(h,groups,x,y):
    start=(x,y,neg(add(x,y)));paths=[];vertices=[];mom={};next_id=2
    for p,g in zip(start,groups):
        path=[p];vs=[0]
        for i in g:
            vs.append(next_id);mom[next_id]=h[i];next_id+=1
            path.append(add(path[-1],h[i]))
        paths.append(path);vertices.append(vs+[1])
    ct=((1,0,-1),(0,1,-1));marked=[];edges=[]
    for j,(path,vs) in enumerate(zip(paths,vertices)):
        edges.extend((v,w,p,j) for v,w,p in zip(vs,vs[1:],path))
    for f in ct:
        pmap={0:lift(x,y,*f[:2]),1:lift(paths[0][-1],paths[1][-1],*f[:2])}
        for j,(path,vs,g) in enumerate(zip(paths,vertices,groups)):
            for k,idx in enumerate(g):pmap[vs[k+1]]=lift(path[k],h[idx],f[j],0)
        for vdir in ct:
            vec=[]
            for v,w,p,j in edges:
                d=add(pmap[v],neg(pmap[w]));assert dot(p,d)==0
                vec.extend(-vdir[j]*a for a in d)
            marked.append(vec)
    e=[tuple(int(i==j) for i in range(5)) for j in range(5)]
    cols=[]
    for vertex in range(next_id):
        if vertex not in mom:ans=e
        else:
            p=mom[vertex];k=next(j for j,v in enumerate(p) if v)
            ans=[tuple(p[k]*a-p[i]*b for a,b in zip(e[i],e[k])) for i in range(5) if i!=k]
        for a,b in combinations(ans,2):
            B=wedge(a,b);vec=[]
            for v,w,p,j in edges:
                sign=int(v==vertex)-int(w==vertex);vec.extend(sign*a for a in contraction(p,B))
            cols.append(vec)
    vals,rank=normal_form(cols,marked)
    K=kernel(rows_for(h,groups));assert len(K)==1
    (A,),(B,),(C,)=normal_linear(K,x,y)
    dis=(C-A-B)**2-4*A*B
    if dis==0:return {'discriminant':'0'}
    # z^2,w^2,zw multiply u by -A,-B,(A+B-C)/2 respectively.
    def wr(a,b,i,j):return a[i]*b[j]-a[j]*b[i]
    u,v,s,t=vals;nonzero=[]
    for i,j in combinations(range(len(u)),2):
        c=-A*wr(s,u,i,j)-B*wr(t,v,i,j)+(A+B-C)/2*(wr(s,v,i,j)+wr(t,u,i,j))
        if c:nonzero.append((i,j,str(c)))
    return dict(rank=rank,degree_two_columns=len(cols),linear_coefficients=list(map(str,(A,B,C))),discriminant=str(dis),
                nonzero_wedge_components=len(nonzero),first=nonzero[:3],
                marked_coset_rank=len(echelon([tuple(int(x*__import__('math').lcm(*(y.denominator for y in w))) for x in w) for w in vals])))
def main():
    inp=HERE/'holomorphic-cut-socle.json';z=json.loads(inp.read_bytes());res=[]
    for name in ('released','seven_in_three'):
        h=z[name]['momenta'];g=z[name]['examples']['9']['groups']
        r=compute(h,g,(2,3,5,7,11),(13,17,19,23,29));res.append(dict(fixture=name,groups=g,result=r))
    rec=dict(results=res,pins={p.name:sha256(p.read_bytes()).hexdigest() for p in (inp,Path(__file__),HERE/'cut_cycle_ward.py',HERE/'holomorphic_cut_socle.py')})
    print(json.dumps(rec,indent=2))
    if '--save' in sys.argv:(HERE/'cut-quadratic-symbol.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()

