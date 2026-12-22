"""Recoil inside the common neutral null five-space stabilizer."""
from fractions import Fraction as Q
from itertools import combinations
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat
from A0019_upper_pencil import upper_rows,ip,add,sc,compact,mv,chart,P,controls,ROOT
from A0019_upper_tensor import waves,mod,DUAL,dense,tensor,push,full,evaluate
from A0020_cayley import directions,CUTS
from math import prod
def kernel(rows):
    A=fmpq_mat([[str(x) for x in row] for row in rows]);R,k=A.rref()
    piv=[next(j for j in range(A.ncols()) if R[i,j]) for i in range(k)]
    return [compact([Q(1) if i==j else -Q(str(R[piv.index(i),j])) if i in piv else Q(0) for i in range(A.ncols())]) for j in range(A.ncols()) if j not in piv]
def densegen(z,row,G):
    ps=z[0];mom=[dense(p) for p in ps];B=np.array([mom[i] for i in (0,2,4,5,8)]).T
    a=np.array(row['a'],dtype=np.int64);b=np.array(row['b'],dtype=np.int64)
    M=np.array([[mod(q) for q in v] for v in G],dtype=np.int64)
    K=(np.outer(a,b@M%P)-np.outer(b,a@M%P))%P
    I=np.eye(11,dtype=np.int64);T=I.copy();T[:,:5]=B
    Ti=I.copy();Ti[5:10,:5]=-B[5:10]
    D=np.zeros((11,11),dtype=np.int64);D[:5,:5]=K;D[5:10,5:10]=-K.T
    J=T@D%P@Ti%P
    assert not np.any((J[DUAL]+J[DUAL].T)%P) and not np.any(J[:5,5:])
    return J,mom
def rotate(z,row,G,w):
    J,mom=densegen(z,row,G);K2=J@J%P;delta=mod(Q(row['delta']))
    q=(1+delta*w*w)%P
    A=(np.eye(11,dtype=np.int64)+2*w*pow(q,-1,P)%P*((J+w*K2)%P))%P
    assert np.array_equal((A[DUAL,:].T@A)%P,np.eye(11,dtype=np.int64)[DUAL])
    I=row['split'];fs=[tensor(f) for f in z[1]]
    pp=[A@r%P if j in I else r for j,r in enumerate(mom)]
    ff=[push(f,A) if j in I else f for j,f in enumerate(fs)]
    assert not np.any(sum(pp)%P) and all(not int(v@v[DUAL])%P for v in pp)
    for f in ff[:8]:
        assert not np.any(f[:5]) and not np.any(f[10])
    return pp,ff,A
def main():
    st=perf_counter();ids=chart()[0];g,h,x1,x2,scales,slopes,lam=upper_rows()
    ref=json.loads((ROOT/'A0019-upper-tensor.json').read_bytes());op=ref['ordered_operator']
    S=(0,2,4,7);rows=[];tot=0
    for (i,s,t,G),l in zip(slopes,lam):
        controls()
        dirs=kernel([mv(G,x) for x in (add(*(ids[j] for j in S)),x1,x2)])
        assert len(dirs)==2
        row=directions(G,ids,S,None,dirs,32);assert row
        exc=row['exceptional_at_center']
        assert all(len(set(c)&{8,9})!=1 for c in exc)
        z=waves(ref['fixture'],ref['orientation_axis'],s,t,h);nn=[dense(z[2](x)) for x in (x1,x2)]
        expected=[mod(evaluate(z,z[2](x),op)) for x in (x1,x2)]
        vals=[];nodes=row['nodes'];J,_=densegen(z,row,G)
        assert all(not np.any(J@v%P) for v in nn)
        for w in nodes:
            pp,ff,A=rotate(z,row,G,w)
            v=[full((pp,ff,z[3],z[4]),v,op) for v in nn]
            d=(1+mod(Q(row['delta']))*w*w)%P
            vals.append([pow(d,16,P)*u%P for u in v])
        L=[prod(nodes)%P*pow(w*prod(k-w for k in nodes if k!=w)%P,-1,P)%P for w in nodes]
        recon=[sum(a*z[j] for a,z in zip(L,vals))%P for j in range(2)]
        assert recon==expected
        tot=(tot+mod(l)*(recon[0]-recon[1]))%P
        rows.append(dict(root=i,s=str(s),t=str(t),outer_weight=str(l),regular_recoil=recon,**row))
    assert tot==mod(Q(ref['original']))
    print(json.dumps(dict(prime=P,slopes=len(rows),nodes_per_slope=33,harmonics=16,
        all_channel_units=sum(v['channel_tests'] for v in rows),center_one_charge_units=12*254*2,
        raw_top_graph_products=12*2*231*8*2,elementary_upper=12*33*2*231*8*2,
        rational_target=ref['original'],modular_reconstruction=tot,rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
