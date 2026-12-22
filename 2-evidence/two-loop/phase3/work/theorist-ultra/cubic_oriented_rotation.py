"""One mixed physical rotation on the converted determinant and the two remaining eight-spinors."""
from cubic_primitive_blocks import parts4,root,move
from cubic_extreme_labels import *
from itertools import product
from collections import defaultdict,Counter
import numpy as np
def run(save,P):
    prev=ROOT/'cubic-primitive-blocks-65521.json';earlier=json.loads(prev.read_bytes())['rows'];out=[]
    # In the 4-spinor basis (p1,p1*,p2,p2*) diagonalize the Clifford direction selected in the complement.
    pos=(0,2);neg=(1,3);q=(1,-1,1,-1);H=(1,-1,-1,1)
    G=np.zeros((4,4),int);eps=np.array([[0,1],[-1,0]],int);G[np.ix_(neg,pos)]=eps;G[np.ix_(pos,neg)]=-eps
    J=np.zeros((4,4),int);J[np.ix_(pos,neg)]=np.eye(2,dtype=int);J[np.ix_(neg,pos)]=-np.eye(2,dtype=int)
    assert np.array_equal(G@G,np.eye(4,dtype=int)) and np.array_equal(G.T@J@G,J) and not np.any(G@np.diag(q)+np.diag(q)@G)
    R=G@np.diag(H);assert not np.any(R.T@J+J@R) and not np.any(R@np.diag(H)-np.diag(H)@R)
    generators={'native':[(2,0,1),(1,3,-1)],'absolute':[(i,j,int(R[j,i])) for i in range(4) for j in range(4) if R[j,i]]}
    def bits(t):return [i for i in range(8) if t>>i&1]
    def mixed(k,r):
        return all(4*t-2*k+r in (-2,2) for t in range(max(0,k-3),min(k,3)+1))
    for ar in earlier:
        d=ar['occupations'];e,f=d[1:3];X=parts4(6);bs=defaultdict(list);ctrl=defaultdict(list)
        for m in range(256):
            if m.bit_count()!=e:continue
            for n in range(256):
                if n.bit_count()!=f or root(m)[0]+root(n)[0]:continue
                occ=bits(m)+bits(n);rr=sum(q[i%4]*(1 if i<4 else -1) for i in occ);h=sum(H[i%4] for i in occ)
                for x in X:
                    k=x[0]+x[2];b=h+sum(i*j for i,j in zip(H,x))
                    if b<0 or b%2:continue
                    if mixed(k,rr):bs[b//2].append((x,m,n))
        res=[]
        for mode in ('absolute','native'):
            for l,src in sorted(bs.items()):
                if mode=='absolute' and l or mode=='native' and (not l or l%2):continue
                # Sparse row reduction on the permitted mixed weights only.
                eq=defaultdict(dict)
                def put(key,i,c):
                    row=eq[key];z=(row.get(i,0)+c)%P
                    if z:row[i]=z
                    elif i in row:del row[i]
                for i,(x,m,n) in enumerate(src):
                    if mode=='native':
                        perm=[next(j for j in range(4) if G[j,b]) for b in range(4)]
                        signs=[int(G[perm[b],b]) for b in range(4)]
                        y=[0]*4;coef=1
                        for b,z in enumerate(x):y[perm[b]]+=z;coef*=signs[b]**z
                        def reflect_mask(t):
                            ds=[4*(j//4)+perm[j%4] for j in range(8) if t>>j&1]
                            sg=(-1)**sum(h>g for k,g in enumerate(ds) for h in ds[:k])
                            for j in range(8):
                                if t>>j&1:sg*=signs[j%4]
                            return sum(1<<j for j in ds),sg
                        p0,sg0=reflect_mask(m);p1,sg1=reflect_mask(n)
                        put(('component',x,m,n),i,1);put(('component',tuple(y),p0,p1),i,-coef*sg0*sg1)
                    for a,b,sg in generators[mode]:
                        if x[a]:
                            y=list(x);y[a]-=1;y[b]+=1;put(('normal',tuple(y),m,n),i,sg*x[a])
                        for h,t in enumerate((m,n)):
                            for j in (0,4):
                                r=move(t,a+j,False)
                                if r:
                                    z=move(r[0],b+j,True)
                                    if z:put(('normal',x,m if h else z[0],z[0] if h else n),i,sg*r[1]*z[1])
                    for a in range(4):
                        for h,t in enumerate((m,n)):
                            r=move(t,a+4,False)
                            if r:
                                z=move(r[0],a,True)
                                if z:put(('U',x,m if h else z[0],z[0] if h else n),i,r[1]*z[1])
                    for a in range(8):
                        r=move(n,a,False);z=move(m,a,True)
                        if r and z:put(('transfer',x,z[0],r[0]),i,r[1]*z[1])
                    for b,xb in enumerate(x):
                        if not xb:continue
                        y=list(x);y[b]-=1;y=tuple(y)
                        for h,t in enumerate((m,n)):
                            for a in (0,1):
                                for op,b0,sg in ((1,b,1),(0,b^1,(-1)**(b%2))):
                                    r=move(t,4*a+b0,bool(op))
                                    if r:put((h,a,op,y,m if h else r[0],r[0] if h else n),i,sg*xb*r[1])
                    for aa,bb in ((0,0),(0,1),(1,1)):
                        for op in ([0,1] if f==4 else [0]):
                            for a1,a2 in ((aa,bb),(bb,aa)):
                                for b in range(4):
                                    z=move(n,4*a1+b,bool(op))
                                    if z:
                                        v=move(z[0],4*a2+(b^1),bool(op))
                                        if v:put(('middle',aa,bb,op,x,m,v[0]),i,z[1]*v[1]*(-1)**(b%2))
                piv={}
                for row in sorted(eq.values(),key=len):
                    while row:
                        k=min(row);z=row[k];old=piv.get(k)
                        if old is None:
                            piv[k]={t:u*pow(z,-1,P)%P for t,u in row.items()};break
                        for t,u in old.items():
                            c=(row.get(t,0)-z*u)%P
                            if c:row[t]=c
                            elif t in row:del row[t]
                    if len(piv)==len(src):break
                null=len(src)-len(piv);res.append([mode,l,len(src),len(piv),null])
        capA=min(ar['absolute'],next((v[-1] for v in res if v[0]=='absolute'),0));capN=[min(t,next((v[-1] for v in res if v[0]=='native' and v[1]==l),0)) for l,t in zip((2,4,6,8,10),ar['native'])]
        out.append(dict(occupations=d,absolute=capA,native=capN,weight_blocks=res));print(d,capA,capN,flush=True)
    data=dict(prime=P,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),prev,ROOT/'cubic_primitive_blocks.py')},rows=out,all_converted_native=[0,1,0,0,0])
    if save:(ROOT/('cubic-oriented-rotation-'+str(P)+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv,next((int(a) for a in sys.argv if a.isdecimal()),65521))
