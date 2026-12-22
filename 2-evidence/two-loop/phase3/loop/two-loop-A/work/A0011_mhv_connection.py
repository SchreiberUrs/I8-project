"""Four-plane completion of the E quintic MHV residue with a common light-cone reference.
The two candidate connection terms contract its two derivatives with the graviton or dotted spin connection."""
from A0011_mhv_reference import br,terms,Q,T,W
from flint import fmpq_mat
from itertools import combinations
from math import prod
def curv(t,others,a,b,insert=None):
    c,d,f=[i for i in others if i not in (a,b)]
    edges=((a,b,4),(c,d,2),(d,f,2),(f,c,2))
    def db(i,k):return br(t[i],t[k])
    base=prod(db(i,k)**n for i,k,n in edges)
    if insert is None:return base
    leg,new=insert;v=0
    for i,k,n in edges:
        if leg not in (i,k):continue
        delta=db(new,k) if i==leg else db(i,new)
        v+=n*delta*prod(db(x,y)**(z-int((x,y)==(i,k))) for x,y,z in edges)
    return v
def connection(l,t,ref):
    u=[br(a,ref) for a in l];g=0;spin=0
    for i in range(6):
        others=[h for h in range(6) if h!=i]
        for a,b in combinations(others,2):
            d=br(t[i],t[a])*br(t[i],t[b]);K=curv(t,others,a,b)
            g+=d*u[a]*u[b]*K/u[i]**2
            spin+=d*(u[b]*curv(t,others,a,b,(a,i))+u[a]*curv(t,others,a,b,(b,i)))/u[i]
    return g,spin
def rows(l,t):
    refs=[(Q(1),Q(k)) for k in (3,7,11,17,23,31) if all(br(q,(1,k)) for q in l)]
    return [[sum(terms(l,t,v).values()),*connection(l,t,v)] for v in refs]
def main():
    vals=[];diff=[]
    for seed in (137,142,281):
        l,t=T.m.frame(6,seed);z=rows(l,t);vals.append(z[0])
        diff.extend([[str(v-w) for v,w in zip(r,z[0])] for r in z[1:]])
    A=fmpq_mat(diff);print(A.rank(),A.rref()[0].tolist()[:3])
if __name__=='__main__':main()

