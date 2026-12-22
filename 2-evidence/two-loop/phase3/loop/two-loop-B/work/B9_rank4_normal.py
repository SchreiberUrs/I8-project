"""Exact first normal Ward complex on a nonsoft maximal-isotropic four-plane.
Allowed fields retain the full two-component Spin(3) spinor. Use an sl2(Q) basis for three spectator vectors.
"""
from B8_nine_plane_d9 import W,sha256,json,fmpz_mat
from flint import fmpq_mat as Mat
from itertools import combinations,product
from pathlib import Path
from functools import cache

I=((1,0),(0,1));H=((1,0),(0,-1));E=((0,1),(0,0));F=((0,0),(1,0))
def matrices(types,ambient):
    return [(H,E,F) if k=='c' and ambient else (H,) if k=='c' else (I,) for k in types]

def states(mats,grade,ghost):
    n=len(mats);rows=[]
    for full in combinations(range(n),grade):
        for v in product(*[range(len(m)) if i in full else range(2) for i,m in enumerate(mats)]):
            for k in range(ghost+1):
                rows.append((full,v,k))
    return rows

def diff(mats,g,j):
    before=states(mats,g,j);after=states(mats,g+1,j+1)
    rev={x:i for i,x in enumerate(after)};M=Mat(len(after),len(before))
    for k,(full,v,u) in enumerate(before):
        for i,m in enumerate(mats):
            if i in full:continue
            sign=(-1)**sum(z<i for z in full)
            for a,X in enumerate(m):
                for b in (0,1):
                    x=X[v[i]][b]
                    if not x:continue
                    w=list(v);w[i]=a
                    ix=(tuple(sorted((*full,i))),tuple(w),u+int(b==1))
                    M[rev[ix],k]+=sign*x
    return M

def ker(A):
    reduced,p=A.rref()
    pivots=[next(i for i in range(A.ncols()) if reduced[j,i]) for j in range(p)]
    free=[i for i in range(A.ncols()) if i not in pivots]
    K=Mat(A.ncols(),len(free))
    for j,k in enumerate(free):
        K[k,j]=1
        for i,f in enumerate(pivots):K[f,j]=-reduced[i,k]
    assert A*K==Mat(A.nrows(),K.ncols())
    return K

def lift(mats,small,deg):
    s=states(mats,deg,deg);t=states(small,deg,deg)
    pos={x:j for j,x in enumerate(s)}
    return [pos[q] for q in t]

def columns(A,B):
    return Mat([u+v for u,v in zip(A.tolist(),B.tolist())])

def sl2(A,states_list,counter):
    # Only needed on the all-v (or all scalar projection) block. Both the
    # unfilled hole and the ghost polynomial coefficient transform by the dual doublet.
    rev={x:j for j,x in enumerate(states_list)}
    out=Mat(len(rev),len(rev))
    for j,(full,v,u) in enumerate(states_list):
        holes=[i for i in range(len(v)) if i not in full]
        for i in holes:
            for t in range(2):
                z=-A[v[i]][t]
                if z:
                    w=list(v);w[i]=t;out[rev[full,tuple(w),u],j]+=z
        for s,n in ((0,counter-u),(1,u)):
            for t in range(2):
                z=-n*A[s][t]
                if z:out[rev[full,v,u+(t-s)],j]+=z
    return out

def calculate(types):
    small=matrices(types,False);big=matrices(types,True)
    ans={};runs=[]
    for name,mats in [('plane',small),('ambient',big)]:
        M=diff(mats,0,0);D=diff(mats,1,1)
        assert D*M==Mat(D.nrows(),M.ncols())
        K=ker(D);rank=M.rank();ans[name]=dict(dim=[M.ncols(),M.nrows(),D.nrows()],rank=[rank,D.ncols()-K.ncols()],H1=K.ncols()-rank)
        runs.append((M,D,K))
    M,D,K=runs[0]
    row_idx=lift(big,small,1);kfull=runs[1][2]
    img=Mat([kfull.tolist()[i] for i in row_idx])
    assert D*img==Mat(D.nrows(),img.ncols())
    ans['restriction_rank']=columns(M,img).rank()-M.rank()
    if 'c' not in types:
        st=states(big,1,1)
        generators=[sl2(x,st,1) for x in (H,E,F)]
        hh,ee,ff=generators
        assert ee*ff-ff*ee==hh
        C=hh*hh+2*(ee*ff+ff*ee)
        k=runs[1][2];coefficient=24
        assert columns(M,C*k-coefficient*k).rank()==M.rank()
        ans['ambient_casimir']=coefficient
    if types=='cvvv':
        assert ans['restriction_rank']==1
        rows=kfull.tolist()
        for j in range(kfull.ncols()):
            col=Mat([[rows[i][j]] for i in row_idx])
            if columns(M,col).rank()>M.rank():break
        else:raise RuntimeError('no restricting class')
        dual=ker(M.transpose())
        for i in range(dual.ncols()):
            d=Mat([[dual[z,i] for z in range(dual.nrows())]])
            value=(d*col)[0,0]
            if value:break
        assert value
        ans['distinguished_rep']=[str(rows[i][j]) for i in range(len(rows))]
        ans['plane_read']=[str(d[0,i]/value) for i in range(d.ncols())]
        ans['read_value']='1'
    return ans

def main():
    cases={k:calculate(k) for k in ('cc','cvvv','vvvvvv')}
    assert [(d['plane']['H1'],d['ambient']['H1'],d['restriction_rank']) for d in cases.values()]==[(1,0,0),(3,1,1),(5,5,5)]
    dst=W/'B9-rank4-normal.json'
    dst.write_text(json.dumps(dict(cases=cases,script_sha256=sha256(Path(__file__).read_bytes()).hexdigest()),separators=(',',':'))+'\n')
    for k,d in cases.items():print(k,d['plane'],d['ambient'],d['restriction_rank'],flush=True)
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
