"""Rational hard product decomposition and scalar dual on the adapted balanced angular sites."""
from rank_three_angular_fields import *
from charged_variable_lift import small_rref
from rank_three_angular_sites import rank,parts,coords
from fractions import Fraction as Q
from hashlib import sha256
from math import prod
from itertools import product
def blocks(r):
    zz=[at(Q(0),j,0) for j in [2*r,2*r+1]];out=[]
    for i in range(2):
        A=[charge(q[2])[i] for q in zz];B=[charge(q[3])[1-i] for q in zz];I=sorted(set().union(*A));J=sorted(set().union(*B))
        M=[[sum(a.get(x,0)*b.get(y,0) for a,b in zip(A,B)) for y in J] for x in I]
        rr=rank(M) if I and J else 0
        if not rr:continue
        if rr==2:out.extend(zip(A,B));continue
        h,k=next((h,k) for h,v in enumerate(M) for k,x in enumerate(v) if x)
        a={I[t]:v[k] for t,v in enumerate(M) if v[k]};b={J[j]:v/M[h][k] for j,v in enumerate(M[h]) if v}
        assert all(a.get(x,0)*b.get(y,0)==M[t][v] for t,x in enumerate(I) for v,y in enumerate(J));out.append((a,b))
    return out
def terminal(x):
    return prod(-v/(s-v) for v in x if v!=s)
def run(save):
    assert ADAPTED and '--balanced' in sys.argv
    sri=load('rank-three-balanced-sites.json');nodes=list(map(Q,sri['s_nodes'][:6]));weights=[prod(-v/(s-v) for v in nodes if v!=s) for s in nodes]
    assert all(sum(w*s**k for w,s in zip(weights,nodes))==int(k==0) for k in range(6))
    b=[blocks(i) for i in range(2)];assert list(map(len,b))==[2,2]
    ranks=[];count=0
    for c,rec in zip(CENS,CUR):
        p,z=parts(c);d=tuple(map(Q,rec['split_velocities']));splits=(add(z,d),add(z,scale(-1,d)),d)
        for vecs,beta in zip(splits,rec['regulator']):
            B=[tuple(map(Q,v)) for v in beta['beta']]
            for rho,s in product(RHO,nodes):
                ranks.append(rank(coords(p,vecs,B,rho,s)));count+=501
    assert set(ranks)=={7}
    def enc(f):return {str(k):str(v) for k,v in f.items()}
    obj=dict(verified_input_sha256={f:sha256((hc.HERE/f).read_bytes()).hexdigest() for f in ['rank-three-balanced-sites.json','rank-three-axis-centers.json','five-three-ordinary-exact.json']},hard_pairs=[[[enc(a),enc(v)] for a,v in group] for group in b],angular_s=list(map(str,nodes)),angular_weights=list(map(str,weights)),split_velocities=['z+d','z-d','d'],split_weights=['1/2','1/2','-1'],momentum_sites=len(ranks),rank=7,checked_channels_in_scheduled_prefix=count,upper_products=len(RULE['support'])*sum(map(len,b))*len(nodes)*3*2,lower_capacity=2746742)
    obj['complete_capacity']=obj['upper_products']+obj['lower_capacity']
    if save:(hc.HERE/'rank-three-angular-rule.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='ascii')
    print('sites',len(ranks),'rank',set(ranks),'hard terms by recoil',list(map(len,b)),'angular weights',list(map(str,weights)),'upper/total',obj['upper_products'],obj['complete_capacity'],flush=True)
if __name__=='__main__':run('--save' in sys.argv)

