"""All two-identical-top-origin orbital bounds and positive N=6 hard mer­gers."""
from B5_soft_hook_sections import *
from B5_soft_stabilizer_slots import slots
from collections import Counter
def scan():
    rows={}
    for n in range(3,19,3):
        d=Counter()
        for v in slots(2,2,n,1).values():d.update(v)
        if d:rows[n]=d
    print('seven-field h1 orbital rows',rows,flush=True)
    for n,d in rows.items():
        L=9-n//3
        print('N',n,'Bose multiplicities',{nu:mult(5,(L,L)+nu) for nu in d},flush=True)
    return rows
def run_hook(nu):
    L=7;f=Hook(5);rng=random.Random(4198+nu[0]);N=sum(nu)
    def evaluate(t,w):
        out=f.sg[:,None]
        for a,ids in zip(t,w):
            for i in ids:out=out*a[i]%P
        return out.sum(axis=0)%P
    dims=[mult(n,(L+n-5,L+n-5)+nu) for n in (5,6)]
    tabs=f.raw(frames4(5,24,169));ws=[];cols=[]
    while len(cols)<dims[0]:
        w=tuple(tuple(sorted(rng.choices(range(a),k=k))) for a,k in zip((10,10,5),(L-nu[0],nu[0]-nu[1],nu[1])))
        v=evaluate(tabs,w)
        if len(rr(np.array(cols+[v]).T,P)[1])>len(cols):cols.append(v);ws.append(w)
    def section(z):
        t=f.raw(z);return np.column_stack([evaluate(t,w) for w in ws])
    merged=merge(frames4(6,32,819),section)
    print('N6',nu,'dimensions',dims,'basis',cert(np.array(cols).T),'merger',cert(merged),flush=True)
    assert cert(merged)[0]==dims[0]
if __name__=='__main__':
    scan()
    for nu in ((5,1),(4,2),(3,3)):run_hook(nu)

