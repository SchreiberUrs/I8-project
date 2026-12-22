"""Highest-vector equations in the three-label converted determinant and the two remaining chiral sites."""
from cubic_extreme_labels import *
from itertools import product
from collections import defaultdict,Counter
from flint import nmod_mat
def parts4(s):
    return [(i,j,k,s-i-j-k) for i in range(s+1) for j in range(s-i+1) for k in range(s-i-j+1)]
def root(A):
    return ((A&15).bit_count()-(A>>4).bit_count(),sum((1 if i%4==0 else -1 if i%4==1 else 0)*(A>>i&1) for i in range(8)),sum((1 if i%4==2 else -1 if i%4==3 else 0)*(A>>i&1) for i in range(8)))
def move(m,i,on):
    if bool(m>>i&1)==on:return None
    return m^(1<<i),(-1)**((m% (1<<i)).bit_count())
def bwgt(x):return (x[0]-x[1],x[2]-x[3])
def run(save,p=65521):
    out=[]
    for e,f in ((5,3),(4,4)):
        X=parts4(6);M=[m for m in range(256) if m.bit_count()==e];N=[m for m in range(256) if m.bit_count()==f]
        blocks=defaultdict(list)
        for m in M:
            a,b,c=root(m)
            for n in N:
                a1,b1,c1=root(n)
                if a+a1:continue
                for x in X:
                    u,v=bwgt(x);u+=b+b1;v+=c+c1
                    if u>=v>=0:blocks[u,v].append((x,m,n))
        rows=[]
        for (u,v),src in sorted(blocks.items(),key=lambda z:len(z[1])):
            # Work weight by weight, keeping each equation sparse until needed.
            dim=len(src);piv={}
            def reduce(V):
                while V:
                    t=min(V);r=V[t];B=piv.get(t)
                    if B is None:
                        q=pow(r,-1,p);piv[t]={k:(b*q)%p for k,b in V.items()};return
                    for k,b in B.items():
                        z=(V.get(k,0)-r*b)%p
                        if z:V[k]=z
                        elif k in V:del V[k]
            eq=defaultdict(dict)
            def put(k,i,c):
                d=eq[k];z=(d.get(i,0)+c)%p
                if z:d[i]=z
                elif i in d:del d[i]
            for i,(x,m,n) in enumerate(src):
                for k,(a,b,sg) in enumerate(((2,0,1),(1,3,-1),(3,2,1))):
                    key='sp'+str(k//2)
                    if x[a]:
                        y=list(x);y[a]-=1;y[b]+=1;put((key,tuple(y),m,n),i,sg*x[a])
                    for h,t in enumerate((m,n)):
                        for side in (0,4):
                            r=move(t,a+side,False)
                            if r:
                                z=move(r[0],b+side,True)
                                if z:put((key,x,m if h else z[0],z[0] if h else n),i,sg*r[1]*z[1])
                for a in range(4):
                    for h,t in enumerate((m,n)):
                        r=move(t,a+4,False)
                        if r:
                            z=move(r[0],a,True)
                            if z:put(('rot',x,m if h else z[0],z[0] if h else n),i,r[1]*z[1])
                for a in range(8):
                    r=move(n,a,False);z=move(m,a,True)
                    if r and z:put(('transfer',x,z[0],r[0]),i,r[1]*z[1])
                # Primitive for the middle, self-paired residual site for all three quaternionic forms.
                for aa,bb in ((0,0),(0,1),(1,1)):
                    for op in ([0,1] if f==4 else [0]):
                        for a1,a2 in ((aa,bb),(bb,aa)):
                            for b in range(4):
                                z=move(n,4*a1+b,bool(op))
                                if z:
                                    v2=move(z[0],4*a2+(b^1),bool(op))
                                    if v2:put(('middle',aa,bb,op,x,m,v2[0]),i,z[1]*v2[1]*(-1)**(b%2))
                for b,xb in enumerate(x):
                    if not xb:continue
                    y=list(x);y[b]-=1;y=tuple(y)
                    for h,t in enumerate((m,n)):
                        for a in (0,1):
                            for op,site,sg in ((1,b,1),(0,b^1,(-1)**(b%2))):
                                r=move(t,4*a+site,bool(op))
                                if r:put((h,a,op,y,m if h else r[0],r[0] if h else n),i,sg*xb*r[1])
            for V in sorted(eq.values(),key=len):
                if V:reduce(V)
                if len(piv)==dim:break
            k=dim-len(piv);rows.append([u,v,dim,k]);print(e,f,u,v,dim,k,flush=True) if k else None
        sp=[];ab=0;ang=Counter()
        for a,b,d,k in rows:
            if not k:continue
            assert (a+b)%2==0;A=(a+b)//2;B=(a-b)//2
            for u in range(B,A+1):
                for v in range(-B,B+1):
                    sp.append([u,v,k]);ab+=k*int(not u%2 and not v%2)
                    for l in range(abs(v),u+1):ang[l]+=k
        out.append(dict(occupations=[6,e,f,2,2],max_weight_block=max(map(len,blocks.values())),highest=rows,absolute=ab,native=[ang[l] for l in (2,4,6,8,10)],spin4=sp))
        print('caps',e,f,ab,out[-1]['native'],flush=True)
    z=dict(prime=p,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'cubic-extreme-labels.json',ROOT/'gale-cubic-labels.json')},rows=out)
    if save:(ROOT/('cubic-primitive-blocks-'+str(p)+'.json')).write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv,next((int(a) for a in sys.argv if a.isdecimal()),65521))
