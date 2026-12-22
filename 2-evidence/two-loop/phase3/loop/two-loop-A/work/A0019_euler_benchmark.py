"""Nontrivial degree-nine Euler change and its ten-field tail on an ordinary upper node."""
from itertools import combinations,permutations
from math import prod
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0019_upper_tensor import ROOT,PRIME,DUAL,upper_rows,chart,waves,mod,dense,tensor,push,d2
from A0013_angular_transfer import controls
def node(z,site,G,w):
    h=chart()[0];pp,ff,_,_,_=z
    fields=[tensor(f) for f in ff];before=[dense(v) for v in pp]
    g=np.array([[mod(v) for v in r] for r in G],dtype=np.int64)
    H=np.array(h,dtype=np.int64)%PRIME;I=site['leg_order'];refs=site['reference']
    basis=np.vstack([before[i] for i in (0,2,4,5,8)]).T
    q=lambda x,y:int((x@g%PRIME)@y)%PRIME
    rows=[]
    for j,u in enumerate(site['transverse_directions']):
        p=H[I[j]];r=H[refs[j]];v=np.array(u,dtype=np.int64)%PRIME
        rows.append((p+w*v-w*w*q(v,v)*pow(2*q(p,r)%PRIME,-1,PRIME)%PRIME*r)%PRIME)
    Q=(-sum(rows[:8]))%PRIME;d=2*q(Q,rows[8])%PRIME
    ninth=q(Q,Q)*rows[8]%PRIME*pow(d,-1,PRIME)%PRIME
    rows=rows[:8]+[ninth,(Q-ninth)%PRIME]
    def reflect(a):
        sq=int(a@a[DUAL])%PRIME
        return (np.eye(11,dtype=np.int64)-2*(a[:,None]*a[DUAL][None,:]%PRIME)*pow(sq,-1,PRIME))%PRIME
    mom=[None]*10;f=[None]*10
    for j,k in enumerate(I):
        mom[k]=basis@rows[j]%PRIME;r=before[refs[j]]
        a=reflect((mom[k]-r)%PRIME)@reflect((before[k]-r)%PRIME)%PRIME
        f[k]=push(fields[k],a)
    return mom,f
def flux(p,c):
    a=p[:,None,None,None]*c[None,:,:,:]
    return (a-a.transpose(1,0,2,3)+a.transpose(1,2,0,3)-a.transpose(1,2,3,0))%PRIME
def stress(a,b,metric):
    bl=b[np.ix_(DUAL,DUAL,DUAL,DUAL)]
    bk=b[:,DUAL][:,:,DUAL][:,:,:,DUAL]
    t=a.reshape(11,-1)@bk.reshape(11,-1).T%PRIME
    # Standard cross stress: the symmetrized three-index contraction and minus half of the full inner.
    return ((t+t.T)*pow(12,-1,PRIME)-metric*(int((a*bl).sum())%PRIME)*pow(48,-1,PRIME))%PRIME
def main():
    st=perf_counter();controls();g,h,x1,x2,scales,slopes,lam=upper_rows()
    j=1;_,s,t,G=slopes[j];site=json.loads((ROOT/'A0019-upper-pencil.json').read_bytes())['rows'][j]
    z=waves(0,1,s,t,h);ns=[dense(z[2](x)) for x in (x1,x2)]
    w=site['nodes'][0];mom,C=node(z,site,G,w);F=[flux(p,c) for p,c in zip(mom,C)]
    metric=np.eye(11,dtype=np.int64)[DUAL]
    pairs=list(combinations(range(10),2));trips=list(combinations(range(10),3))
    triples=[next(((q,int(d2(c,mom[q[0]],mom[q[1]])@mom[q[2]][DUAL])%PRIME) for q in trips if int(d2(c,mom[q[0]],mom[q[1]])@mom[q[2]][DUAL])%PRIME),None) for c in C]
    inner=lambda a,b:int((a*b[np.ix_(DUAL,DUAL,DUAL)]).sum())*pow(6,-1,PRIME)%PRIME
    projectors=[(np.outer(n[DUAL],n[DUAL])%PRIME*pow(int(n@n[DUAL])%PRIME,-1,PRIME)+np.outer(metric[10],metric[10]))%PRIME for n in ns]
    answer=None
    for i,jj in pairs:
        p=(mom[i]+mom[jj])%PRIME;sq=int(p@p[DUAL])%PRIME
        T=stress(F[i],F[jj],metric);assert not np.any(p[DUAL]@T%PRIME)
        vals=[int((u*T).sum())%PRIME for u in projectors]
        if vals[0]==vals[1]:continue
        remain=[k for k in range(10) if k not in (i,jj)]
        for a,b in combinations(remain,2):
            others=[k for k in remain if k not in (a,b)]
            if not all(triples[k] for k in others):continue
            scalar=inner(C[a],C[b])*prod(triples[k][1] for k in others)%PRIME
            if not scalar:continue
            # Nonlinear Einstein source and inverse de Donder branch in the conventions of the A12 stress replay.
            trace=int((T*metric).sum())%PRIME
            H=-(T-metric*(trace*pow(9,-1,PRIME)%PRIME))*pow(sq,-1,PRIME)%PRIME
            ht=int((H*metric).sum())%PRIME;d=H@p[DUAL]%PRIME
            lin=(sq*H-np.outer(p,d)-np.outer(d,p)+np.outer(p,p)%PRIME*ht+metric*(int(p[DUAL]@d)-sq*ht))%PRIME
            assert np.array_equal((T+lin)%PRIME,np.zeros((11,11),dtype=np.int64))
            tail=[v*scalar%PRIME for v in vals]
            endpoint=[int((u*lin).sum())*scalar%PRIME for u in projectors]
            assert tail[0]!=tail[1] and not any((x+y)%PRIME for x,y in zip(tail,endpoint))
            answer=dict(merged_forms=[i,jj],inner_pair=[a,b],six_triples=[(k,triples[k][0]) for k in others],
                eight_field_redefinition_degree=18,actual_channel_mass=sq,scalar=scalar,
                bare_Einstein_tail=tail,linear_Euler_on_propagated_nine_field_vertex=endpoint,
                bare_difference=(tail[0]-tail[1])%PRIME,endpoint_difference=(endpoint[0]-endpoint[1])%PRIME,
                component_Einstein_checks=121)
            break
        if answer:break
    assert answer
    print(json.dumps(dict(prime=PRIME,fixture=0,orientation_axis=1,slope_site=1,ordinary_node=w,benchmark=answer,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
