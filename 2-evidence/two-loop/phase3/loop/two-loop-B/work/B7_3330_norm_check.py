"""Independently wedge the eight common charges on an intrinsic first-velocity bottom."""
from B7_3330_high import geometry,words,np,combinations,Q,wedge,star,side,Counter,json,W,sha256,Path
def qtop(a,b,c):
    w=Counter({i+(j<<8)+(k<<16):x*y*z for i,x in a.items() for j,y in b.items() for k,z in c.items()})
    for g in range(7,-1,-1):
        n=Counter()
        for m,x in w.items():
            for k in range(3):
                h=1<<(8*k+g)
                if not m&h:n[m|h]+=side(h,m)*x
        w={k:v for k,v in n.items() if v}
    return w
def dot(a,b):return sum(x*b.get(k,0) for k,x in a.items())
def run():
    om,_=geometry();G=np.zeros((7,8,8),int);pairs=list(combinations(range(8),2))
    for i,z in enumerate(om):
        for a,b in pairs:G[i,a,b]=z.get((1<<a)+(1<<b),0);G[i,b,a]=-G[i,a,b]
    adj=[{(1<<a)+(1<<b):int((G[i]@G[j])[a,b]) for a,b in pairs if (G[i]@G[j])[a,b]} for i,j in combinations(range(7),2)]
    data=json.loads((W/'B7-3330-high.json').read_bytes())
    cov=Counter({(d,k>>8):Q(x) for d,k,x in data['terms']})
    fixtures=[]
    for i,j,k in [(0,1,2),(0,2,6),(2,4,5)]:
        A=wedge(om[i],adj[list(combinations(range(7),2)).index((j,k))])
        zvec=[]
        for f in om:
            u=Counter()
            for g in adj:
                scale=-Q(dot(wedge(f,g),A),4)
                for m,x in g.items():u[m]+=x*scale
            zvec.append({k:v for k,v in u.items() if v})
        b,c=next((b,c) for ib,b in enumerate(adj) for c in adj[ib:] if dot(wedge(b,c),A))
        b=star(b);c=star(c)
        y=qtop(A,b,c);vy=sum(v*cov[-1,k] for k,v in y.items())
        vz=sum(a*cov[d,k] for d,z in enumerate(zvec) for k,a in qtop(z,b,c).items())
        assert vy and vz==-vy
        fixtures.append([str(vy),str(vz)])
    print('literal eight-charge bottom checks',fixtures,flush=True)
if __name__=='__main__':run()
