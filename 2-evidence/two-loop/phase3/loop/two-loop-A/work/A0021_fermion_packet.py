"""World-index Rarita and commuting spin-ghost Green functions on four physical metric waves."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,permutations
from math import gcd,lcm,prod
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat,fmpz_mat
from A0012_physical_kernels import free,csr_matrix,eye,kron
from scipy.sparse import bmat,coo_matrix
from A0021_fixture import waves,eta,dual
from A0021_einstein_packet import Einstein
from A0021_pauli_volume import subs
from A0013_angular_transfer import controls

N=(4,9,10);T=tuple(i for i in range(11) if i not in N)
I=np.eye(11,dtype=np.int64);zero32=csr_matrix((32,32),dtype=np.int64);zero352=csr_matrix((352,352),dtype=np.int64)
def scalar(A,j):
    d=A.copy()
    if d.nnz:
        assert np.all(d.data%j==0)
        d.data//=j;d.eliminate_zeros()
    return d
def norm(A):
    g=0
    for x in A:
        if x.nnz:g=gcd(g,int(np.gcd.reduce(np.abs(x.data))))
    return g
def clean(A):
    M=A.tocsr();M.eliminate_zeros();return M
def sgn(a):return (-1)**sum(i>j for k,i in enumerate(a) for j in a[k+1:])
def binom(x,n):return prod((x-i)/(i+1) for i in range(n))
def tetrads(E):
    X=[eta@h for h in E.h];P=[I]
    for s in range(1,16):P.append(sum(X[i]@P[s^(1<<i)] for i in range(4) if s>>i&1))
    scale=128
    return scale,[[int(scale*binom(Q(v,2),s.bit_count()))*k for s,k in enumerate(P)] for v in (1,-1)]
def spin_geometry(E):
    scale,(T0,P)=tetrads(E);_,gm,S,lower=free();g=[gm[dual[i]] for i in range(11)]
    spin={};conn_d=8*scale**2
    for s in range(16):
        assert np.array_equal(sum(T0[t]@P[s^t] for t in subs(s)),scale**2*I*int(s==0))
        assert np.array_equal(sum(P[t]@eta@P[s^t].T for t in subs(s)),scale**2*E.I[s])
        for mu in range(11):
            z=np.zeros((11,11),np.int64)
            for t in subs(s):
                r=s^t;z+=2*E.P[r][mu]*(eta@T0[t]@P[r])
                for a in subs(r):z+=eta@T0[t]@E.G[a][:,mu,:]@P[r^a]
            assert np.array_equal(z,-z.T)
            spin[s,mu]=clean(sum((2*int(z[a,b])*(g[a]@g[b]-int(eta[a,b])*eye(32,format='csr',dtype=np.int64))
                for a,b in combinations(range(11),2) if z[a,b]),start=zero32))
    v=gcd(conn_d,norm(spin.values()));spin={k:scalar(x,v) for k,x in spin.items()};conn_d//=v
    # Independent Clifford-connection compatibility, including curved-coordinate Christoffels.
    gam={(s,i):clean(sum((int(q)*g[a] for a,q in enumerate(P[s][i]) if q),start=zero32)) for s in range(16) for i in range(11)}
    checks=0
    for s in range(16):
        for mu in range(11):
            for i in range(11):
                K=2*conn_d*int(E.P[s][mu])*gam[s,i]
                for t in subs(s):
                    om=spin[t,mu];v=gam[s^t,i]
                    if om.nnz and v.nnz:K+=2*(om@v-v@om)
                    for j,c in enumerate(E.G[t][i,mu]):
                        if c:K+=conn_d*int(c)*gam[s^t,j]
                assert not clean(K).nnz,(s,mu,i)
                checks+=1
    return P,scale,g,spin,conn_d,checks

def principal(E,P,sc,g):
    # Densitized exterior cube V e^{-1}e^{-1}e^{-1}; indices outside the normal metric block stay fixed.
    from functools import cache
    @cache
    def minor(s,a,b):
        if not a:return Q(int(s==0))
        return sum(((-1)**j*Q(int(P[t][a[0],v]),sc)*minor(s^t,a[1:],b[:j]+b[j+1:]) for j,v in enumerate(b) for t in subs(s)),Q())
    @cache
    def triple(ids):
        a,b,c=ids
        return clean(g[a]@g[b]@g[c]-int(eta[a,b])*g[c]+int(eta[a,c])*g[b]-int(eta[b,c])*g[a])
    coeff={};den=1
    for ids in combinations(range(11),3):
        tang=tuple(i for i in ids if i in T);ns=tuple(i for i in ids if i in N)
        for ext in combinations(N,len(ns)):
            keep=tuple(sorted(tang+ext));sg=sgn(tang+ns)*sgn(tang+ext)
            for s in range(16):
                val=sg*sum(Q(E.V[t],E.scale)*minor(s^t,ns,ext) for t in subs(s))
                if not val:continue
                coeff.setdefault((s,ids),[]).append((val,keep));den=lcm(den,val.denominator)
    parts={}
    for (s,ids),pairs in coeff.items():
        W=clean(sum((int(v*den)*triple(k) for v,k in pairs),start=zero32)).tocoo()
        for p in permutations(ids):
            a,b,c=p;parts.setdefault((s,b),[]).append((W.row+32*a,W.col+32*dual[c],sgn(p)*W.data))
    D={}
    for k,blocks in parts.items():
        x,y,z=(np.concatenate(t) for t in zip(*blocks))
        D[k]=coo_matrix((z,(x,y)),shape=(352,352)).tocsr()
    return D,den

def main():
    controls();st=perf_counter();_,p,hs,_=waves(rank=8);E=Einstein(hs[:4],p[:4])
    q=np.array([2,-1,1,3,2,3,1,-2,1,1,3],np.int64);k=eta@q
    P,sc,g,spin,omd,checks=spin_geometry(E);D,dirden=principal(E,P,sc,g)
    spd=omd*dirden;S=free()[2];ident=eye(11,format='csr',dtype=np.int64)
    EB=free()[3];assert not clean(EB@EB+eye(352,format='csr',dtype=np.int64)).nnz
    cur={s:clean(sum((D[t,b]@kron(ident,spin[s^t,b],format='csr') for t in subs(s) for b in range(11)
        if (t,b) in D and spin[s^t,b].nnz),start=zero352)) for s in range(16)}
    gh={s:clean(sum((g[b]@spin[s,b] for b in range(11) if spin[s,b].nnz),start=zero32)) for s in range(16)}
    def dirac(k):return clean(sum((int(v)*a for v,a in zip(k,g) if v),start=zero32))
    def vertex(s,k):
        return clean(cur[s]+omd*sum((int(v)*D[s,b] for b,v in enumerate(k) if v and (s,b) in D),start=zero352))
    # Flat relation K_gf=H slash H, H=1-Gamma Gamma/2, and its full inverse.
    H=2*eye(352,format='csr',dtype=np.int64)-(9*eye(352,format='csr',dtype=np.int64)-S)
    assert not clean(H@S-18*eye(352,format='csr',dtype=np.int64)).nnz
    kk=dirac(k);GG=bmat([[g[i]@kk@g[dual[j]] for j in range(11)] for i in range(11)],format='csr')
    assert not clean(4*vertex(0,k)-spd*(H@kron(ident,kk,format='csr')@H+9*GG)).nnz
    prep=perf_counter()-st;out={}
    def line(tag,rev=False):
        size=352 if tag=='Rarita' else 32
        start=-k-E.P[-1] if rev else k;m=[start+v for v in E.P];mass=[int(v@eta@v) for v in m]
        t0=perf_counter();G=[fmpz_mat(np.eye(size,dtype=np.int64).tolist())];ds=[1];rec={};rc=0;vertices=0
        for s in range(1,16):
            num=dirac(m[s]);N=S@kron(ident,num,format='csr')@S if tag=='Rarita' else num
            div=(81*spd if tag=='Rarita' else omd)*mass[s];r=[]
            for b in subs(s):
                if not b:continue
                j=s^b;K=vertex(b,m[j]) if tag=='Rarita' else gh[b]
                if tag=='Rarita':
                    assert not clean(EB@K+(EB@vertex(b,-m[s])).T).nnz,(s,b)
                    rc+=1
                if not K.nnz:continue
                A=clean(-N@K)
                if not A.nnz:continue
                # Keep integer products. Use one exact common denominator after all predecessors.
                M=fmpz_mat(A.toarray().tolist());r.append((j,M));rec[j,b]=(M,div);vertices+=1
            common=lcm(*(ds[j] for j,M in r)) if r else 1
            total=fmpz_mat(size,size)
            for j,M in r:total+=(M*G[j])*(common//ds[j])
            d=common*div;v=gcd(abs(d),gcd(*(int(x) for x in total.entries())))
            if d<0:v=-v
            G.append(total/v);ds.append(d//v)
        # Literal independent order sums on two columns. Full reversal is checked by the caller.
        seeds=fmpq_mat([[int(i==j) for j in (size//5,size//2)] for i in range(size)]);total=fmpq_mat(size,2);flags=0
        def flag(s,X):
            nonlocal total,flags
            if s==15:total+=X;flags+=1;return
            for b in subs(15^s):
                if (s,b) in rec:
                    M,d=rec[s,b];flag(s|b,(fmpq_mat(M)*X)/d)
        if not rev:
            flag(0,seeds)
            assert total==fmpq_mat(G[-1])*seeds/ds[-1]
        digest=sha256();counts=[]
        for i,x in enumerate(G):
            data=[(j,str(y)) for j,y in enumerate(x.entries()) if y];counts.append(len(data))
            digest.update(str((ds[i],data)).encode())
        ans=dict(positive_subset_entries=counts,nonzero_entries=sum(counts),open_transitions=vertices,literal_flags=flags,
            reciprocal_antisymmetric_vertex_checks=rc,common_denominator_full=str(ds[-1]),exact_payload_sha256=digest.hexdigest(),
            seconds=perf_counter()-t0)
        initial=dirac(start)
        raw=S@kron(ident,initial,format='csr')@S@EB if tag=='Rarita' else initial
        source=81*mass[0] if tag=='Rarita' else mass[0]
        return ans,fmpq_mat(G[-1]*fmpz_mat(raw.toarray().tolist()))/(ds[-1]*source)
    for tag in ('commuting_SUSY_FP','Rarita'):
        controls();out[tag],z=line(tag)
        if tag=='Rarita':
            rev,zz=line(tag,True);assert z==-zz.transpose();out[tag]['full_reversed_entries_checked']=352**2
    print(json.dumps(dict(momentum_rank=8,spin_connection_and_curved_gamma_identities=checks,
        sqrt_vielbein_scale=sc,spin_connection_scale=omd,density_triple_gamma_scale=dirden,
        free_gauge_fixed_symbol_entries=352**2,sectors=out,geometry_seconds=prep,seconds=perf_counter()-st,
        units='Symmetric vielbein, coordinate lower gravitino with flat raised independent components. Gamma-trace gauge has flat principal ghost gamma.partial and full background spin connection; CJS covariant RS derivative uses all background connection and volume terms. No flux or external spinor is included in a pure-metric line.'),indent=2))
if __name__=='__main__':main()

