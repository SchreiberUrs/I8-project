"""The first external SUSY Ward charge on every admissible recoil of the fixed cut."""
from cut_flat_unfolding import solve,vecsum
from cut_quadratic_symbol import normal_form
from cut_cycle_ward import F,HERE,Path,json,sys,sha256,dot,add,neg,lift,wedge,contraction,combinations
from math import lcm
from holomorphic_cut_socle import echelon
def rank(rows):
    return len(echelon([tuple(int(x*lcm(*(F(y).denominator for y in w))) for x in w) for w in rows]))
def main():
    p=HERE/'holomorphic-cut-socle.json';r=HERE/'cut-flat-unfolding.json';info=json.loads(r.read_bytes());d=json.loads(p.read_bytes())['released']
    groups=info['groups'];h=d['momenta'];x=info['x'];y=info['y'];starts=(x,y,neg(add(x,y)))
    edges=[];leaves={};qend=[];vertex=2
    for a,(k,g) in enumerate(zip(starts,groups)):
        left=0
        for j in g:
            edges.append((left,vertex,k,a));leaves[vertex]=(k,j,a);left=vertex;vertex+=1;k=add(k,h[j])
        edges.append((left,1,k,a));qend.append(k)
    def grad(vertex_pot):
        v=[]
        for left,right,k,a in edges:
            a0=contraction(k,vertex_pot[left]) if left in vertex_pot else (0,)*5
            b0=contraction(k,vertex_pot[right]) if right in vertex_pot else (0,)*5
            v.extend(add(a0,neg(b0)))
        return v
    e=[tuple(int(i==j) for j in range(5)) for i in range(5)]
    gauge=[]
    for v in range(vertex):
        if v<2:dual=e
        else:
            _,i,_=leaves[v];R=h[i];pi=next(j for j,k in enumerate(R) if k)
            dual=[[k*R[pi]-l*R[j] for k,l in zip(e[j],e[pi])] for j in range(5) if j!=pi]
        gauge.extend(grad({v:wedge(a,b)}) for a,b in combinations(dual,2))
    flows=((1,0,-1),(0,1,-1));marked=[]
    for f in flows:
        pt={0:lift(x,y,*f[:2]),1:lift(qend[0],qend[1],*f[:2])}
        pt.update({v:lift(k,h[j],f[a],0) for v,(k,j,a) in leaves.items()})
        for c in flows:
            marked.append([c[a]*(t-s) for l,r0,k,a in edges for s,t in zip(pt[l],pt[r0])])
    constraints=[tuple(k if i==j else 0 for i in range(10) for k in h[j]) for j in range(10)]
    constraints+=[tuple(int(i%5==j) for i in range(50)) for j in range(5)]
    def read(b):
        pot={}
        for v,(k,j,a) in leaves.items():
            R=h[j];pi=next(i for i,t in enumerate(R) if t);n=[F(int(i==pi),R[pi]) for i in range(5)]
            pot[v]=wedge(n,b[5*j:5*j+5])
            assert list(contraction(R,pot[v]))==list(b[5*j:5*j+5])
        return grad(pot)
    lift0=solve(constraints,[0]*len(constraints))[1]
    flat=constraints+[tuple(y[i%5]*(int(i//5==0)-int(i//5==1)) for i in range(50))]
    lift1=solve(flat,[0]*len(flat))[1]
    single=[F(t) for v in info['recoils'] for t in v]
    vals,g=normal_form(gauge,marked+list(map(read,lift0+lift1+[single])))
    m=vals[:4];b0=vals[4:4+len(lift0)];b1=vals[4+len(lift0):-1];one=vals[-1]
    piv=next((i,j) for i,j in combinations(range(4),2) if rank([m[i],m[j]])==2)
    M=list(zip(*[m[i] for i in piv]));coef,_=solve(M,one)
    rec=dict(recoil_dimensions=[len(lift0),len(lift1)],gauge_rank=g,cycle_rank=rank(m),
        all_recoil_rank=rank(b0),flat_recoil_rank=rank(b1),flat_with_cycles=rank(b1+m),
        all_with_cycles=rank(b0+m),particular_cycle_indices=piv,particular_coefficients=list(map(str,coef)),
        pins={f.name:sha256(f.read_bytes()).hexdigest() for f in (p,r,Path(__file__),HERE/'cut_quadratic_symbol.py',HERE/'cut_flat_unfolding.py')})
    print(rec)
    if '--save' in sys.argv:(HERE/'cut-unfolded-ward.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
