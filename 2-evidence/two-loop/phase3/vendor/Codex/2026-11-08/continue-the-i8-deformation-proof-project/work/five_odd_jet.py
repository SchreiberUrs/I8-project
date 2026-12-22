"""Leading first-jet angular image of the unique volume-times-alternant freedom."""
from itertools import combinations
import json,numpy as np,sys
import five_odd_contact as O
import five_angular_frames as F
from five_angular_fibre import pairs
root=O.root
def pieces(L,R,p):
    ar=[F.generator_data(L,R,np.eye(4,dtype=np.int64)[[a,b]],p) for a,b in pairs]
    return np.stack([v[0] for v in ar],axis=-1),np.stack([v[1] for v in ar],axis=-1),ar[0][2]
def odd(T,C,s,q,p):
    tt=json.loads((root/'five-odd-contact.json').read_text())['table'];pm=O.P
    u=T[tuple(pm[:,tt[0]].T)];v=C[tuple(pm[:,tt[1]].T)];c=s[tuple(pm[:,tt[2]].T)]*O.sg
    form=(u*c[:,None]).T@v%p
    J=np.array([F.JR[i,j] for i,j in pairs])
    return ((q@J%p)**2%p*((q@form%p*q).sum(axis=-1)%p))%p
def run(p):
    op=np.load(root/f'five-angular-fibre-{p}.npz');out=[]
    for seed in (210,211,212,213,214,215,216):
        try:L,R=F.at(F.init(seed,p),0,p)
        except (AssertionError,ValueError):continue
        T,C,s=pieces(L,R,p);z=odd(T,C,s,op['q2'],p);rr=[]
        for j in range(4):
            row=op[f'D{j}'][:,36:141]@z%p;xs=np.flatnonzero(row)
            rr.append(None if not len(xs) else [int(op[f'r{j}'][xs[0]]),int(row[xs[0]])])
        out.append(dict(seed=seed,nonzero_component_by_order=rr))
        print(seed,rr)
    (root/f'five-odd-jet-{p}.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':run(int(sys.argv[1]))
