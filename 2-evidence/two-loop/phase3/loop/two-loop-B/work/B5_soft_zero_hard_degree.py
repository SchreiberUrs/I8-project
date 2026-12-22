"""Hard-only Bose merger in the N=0 line of the two top-soft sector."""
from B5_soft_hard_section_replay import *
import random
@cache
def base(n):
    f=Family(n);rng=random.Random(4278+n);t=f.tabs(frames(n,64,449+n));cols=[];ws=[]
    dim0=mult(n,(n+4,n+4))
    while len(cols)<dim0:
        w=(tuple(sorted(rng.choices(range(len(f.two)),k=n+4))),())
        v=f.value(t,w)
        if len(rr(np.array(cols+[v]).T,P)[1])>len(cols):cols.append(v);ws.append(w)
    return f,ws
def sections(n,z):
    f,ws=base(n);t=f.tabs(z)
    return np.column_stack([f.value(t,w) for w in ws])
def run():
    dims=[mult(n,(n+4,n+4)) for n in (4,5,6)]
    a=merge(frames(5,22,717),lambda z:sections(4,z))
    b=merge(frames(6,32,946),lambda z:sections(5,z))
    assert not np.any(merge(frames(6,6,991),lambda x:merge(x,lambda z:sections(4,z))))
    print('dimensions',dims,'incoming',cert(a),'outgoing',cert(b),'H upper',dims[1]-cert(a)[0]-cert(b)[0],flush=True)
if __name__=='__main__':run()

