"""Spin(7)-isotypic necessary test at a four-span. Uses the spinor trace normalization."""
from functools import cache
from B5_fourspan_extreme import P,sign,add,fibre,extreme,higher,reduce
from itertools import product,combinations
# Bases in C^6 of two-forms on the four chiral spinor components.
pairs=list(combinations(range(4),2))
def pmove(m,i,j,up):
    if up:
        if m>>i&1 or m>>j&1:return None
        k=m|(1<<j);return k|(1<<i),sign(m,j)*sign(k,i)
    if not (m>>i&1 and m>>j&1):return None
    k=m^(1<<i);return k^(1<<j),sign(m,i)*sign(k,j)
@cache
def form(m,a,b):
    # Q_ab = wedge(th_a th_b g) + contract(*(th_a th_b) g)
    c,d=[i for i in range(4) if i not in (a,b)]
    st=(-1)**(a+b-1)
    out=[]
    for i in range(3):
        for u,v,s in ((a,b,1),(b,a,-1)):
            z=pmove(m,4*i+u,4*(i+3)+v,True)
            if z:out.append((z[0],s*z[1]))
        for u,v,s in ((c,d,st),(d,c,-st)):
            z=pmove(m,4*i+u,4*(i+3)+v,False)
            if z:out.append((z[0],s*z[1]))
    return out
@cache
def normal(m):
    z={}
    for a,b in pairs:
        c,d=[i for i in range(4) if i not in (a,b)]
        s=(-1)**(a+b-1)
        for n,t in form(m,a,b):
            for k,u in form(n,c,d):add(z,k,s*t*u)
    return tuple(z.items())
def C(v,shift,a=2):
    out={}
    for m,x in v.items():
        add(out,m,(a*(a+4)-shift)*x)
        y=pow(2,-1,P)*x%P
        for k,t in normal(m):add(out,k,y*t)
    return out
def full(v,a=2):
    c=C(C(v,14,a),24,a)
    z=higher(v)
    return z|{(1<<24)+m:x for m,x in c.items()}
def run():
    for nu,es in [((0,0,0),'ppp'),((1,1,0),'pmp'),((2,2,0),'pmp'),((4,4,0),'ppp'),((4,2,2),'pmm')]:
        mats={}
        for j,v in enumerate(fibre(nu)):
            z=full(extreme(v,[1 if e=='p' else -1 for e in es]))
            for m,x in z.items():mats.setdefault(m,{})[j]=x
        n=len(fibre(nu))
        print('full',nu,n,n-len(reduce(mats.values(),n)),flush=True)
if __name__=='__main__':run()
