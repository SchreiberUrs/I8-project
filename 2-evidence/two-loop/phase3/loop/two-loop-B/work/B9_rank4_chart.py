"""Check the maximal-four-plane residual normal coordinates from the uncontracted Spin(11) Clifford algebra."""
from B8_plane_reconstruct import Mat, gamma, axis as unit, eye, E, J
from B8_nine_plane_d9 import W,sha256,json
from B9_rank4_normal import ker,columns
from pathlib import Path
from random import Random
from itertools import combinations

def col(A,j):return Mat(A.nrows(),1,[A[i,j] for i in range(A.nrows())])
def stack(*vs):return Mat(sum((v.tolist() for v in vs),[]))
def joint(cols):return Mat([[c[i,0] for c in cols] for i in range(cols[0].nrows())])
def form(v):
    return [(j,k) for j,k in combinations(range(4),2)]
def read(n):
    rng=Random(692+n)
    hh=[[rng.randrange(-4,5) for j in range(4)] for i in range(n-1)]
    hh.append([-sum(z) for z in zip(*hh)])
    h=[Mat(11,1,v+[0]*7) for v in hh]
    # h uses the first four wedge pairs. The remaining pair and the 11th unit span V3.
    spec=[E[4]+E[9],E[4]-E[9],E[10]]
    C=Mat([[int(j==i)*hh[j][k] for j in range(n) for k in range(4)] for i in range(n)]
         +[[int(k==a) for j in range(n) for k in range(4)] for a in range(4)])
    V=ker(C);K=ker(Mat([[1]*n]))
    gh=[gamma(v) for v in h];aligned=stack(*gh)
    vac=joint([unit(32,0),unit(32,16)])
    assert aligned.rank()==30 and aligned*vac==Mat(32*n,2)
    dual=[]
    for v in hh:
        j=next(i for i,x in enumerate(v) if x)
        dual.append(E[5+j]/v[j])
    # Compute d(lambda_i(eta)) at the lost doublet as -slash(h_i) slash(y_i) slash(b_i)/2.
    # Carried in the common ambient Dirac coordinates, so no little-spinor choices are needed.
    beta=[gamma(b)*vac for b in dual]
    def lin(Y):
        return stack(*[-g*gamma(y)*u/2 for g,y,u in zip(gh,Y,beta)])
    vel=[]
    for i in range(V.ncols()):
        Y=[sum((V[j*4+k,i]*E[5+k] for k in range(4)),0*E[0]) for j in range(n)]
        vel.append(lin(Y))
    cvel=[[lin([K[j,i]*p for j in range(n)]) for i in range(K.ncols())] for p in spec]
    # Two separate groups of constant hard-spin adjustments for the two lost parameters.
    def flatten(U):return stack(col(U,0),col(U,1))
    Z=Mat(aligned.nrows(),aligned.ncols())
    base=columns(stack(aligned,Z),stack(Z,aligned))
    # Eliminate in two stages to expose the separate counts of nontrivial c and v.
    base2=columns(base,joint([flatten(x) for x in vel]));nv=base2.rank()-60
    rank=base2.rank()
    stages=[]
    for block in cvel:
        base2=columns(base2,joint([flatten(x) for x in block]))
        next_rank=base2.rank();stages.append(next_rank-rank);rank=next_rank
    assert nv==3*n-10 and stages==[n-5]*3
    # The transverse matrices on the two-dimensional lost spinor are Pauli matrices.
    spin=[]
    for p in spec:
        A=gamma(p)*vac
        m=Mat([[A[i,j] for j in range(2)] for i in (0,16)]);assert vac*m==A and m[0,0]+m[1,1]==0
        assert m*m==(p.transpose()*J*p)[0,0]*eye(2)
        spin.append(m)
    span=Mat([[m[i,j] for i in range(2) for j in range(2)] for m in spin]);assert span.rank()==3
    assert all(spin[i]*spin[j]+spin[j]*spin[i]==Mat(2,2) for i,j in combinations(range(3),2))
    return dict(m=n,hard_rank=30,c_one_plane=stages[0],c_all=stages,v_all=nv,
            H9_normal_codimension=nv+stages[0],eleven_normal_codimension=nv+sum(stages),
            Pauli=[[[str(x) for x in row] for row in m.tolist()] for m in spin])
def main():
    rr=[read(n) for n in (7,8,9,10)]
    f=W/'B9-rank4-chart.json';f.write_text(json.dumps(dict(rows=rr,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (
         Path(__file__),W/'B8_plane_reconstruct.py',W/'B9_rank4_normal.py')}),separators=(',',':'))+'\n')
    print([(r['m'],r['hard_rank'],r['c_one_plane'],r['v_all']) for r in rr],sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
