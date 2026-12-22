"""The complete cubic-order part of the one-origin hard-only Wess--Zumino kernel."""
from B6_one_origin_complete import W,json,np,sha256,flag,calc,raw_int,Hook,Path
from B6_two_origin_orders import exact_order,primitive,det
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat,fmpq_mat
from itertools import combinations
def merge(z,i,j):
    rest=[a for a in range(6) if a not in (i,j)]
    return np.column_stack((z[:,i]+z[:,j],z[:,rest]))
def pred(z,v,words):
    out=np.zeros((3,len(words)),dtype=object)
    for i,j in combinations(range(6),2):
        ac=det(z[:2,[i,j]]);bc=det((z+v)[:2,[i,j]])-ac
        h=exact_order(merge(z,i,j),merge(v,i,j),(4,3,2,2,2,2,2,2),words)
        sg=(-1)**(i+j);out+=sg*ac*h;out[1:]+=sg*bc*h[:-1]
    return out
def run():
    files=[W/'B6-one-origin-complete.json',W/'B6-one-origin-exact-orders.json',W/'B6-two-origin-orders-8821.json',W/'B5-one-soft-hook.json']
    rec,old,lower,hook=[json.loads(p.read_bytes()) for p in files];ws=lower['basis_words'];assert len(ws)==6
    needed=[set(t['rows']) for t in rec['determining']];rows=[]
    for s in sorted(set.union(*needed)):
        z,v=flag(s);a=pred(z,v,ws)
        for d,S in enumerate(needed):
            if s in S:rows.append(primitive(a[d]))
    mat=fmpz_mat(rows);k,n=mat.nullspace()
    basis=[primitive([k[i,j] for i in range(6)]) for j in range(n)];U=fmpz_mat(basis).transpose()
    assert mat.rank()+n==6 and not any(mat*U)
    # Recover these regular incoming sections in the independently certified
    # seven-dimensional regular basis by a rational interpolation.
    f=Hook(6);D=fmpz_mat(old['kernel']).transpose();whole=hook['words'];R=[];B=[];extras=[]
    for s in range(150):
        rng=np.random.default_rng(638187+s);z=np.zeros((4,6),np.int64)
        z[:,:5]=rng.integers(-2,3,(4,5));z[:,5]=-z[:,:5].sum(axis=1)
        zz=raw_int(f,z);zeros=[u*0 for u in zz]
        a=calc((zz,zeros),f.sg,whole,0)[0];a=(fmpz_mat([[int(x) for x in a]])*D).tolist()[0]
        v=pred(z,0*z,ws)[0];v=(fmpz_mat([[int(x) for x in v]])*U).tolist()[0]
        if len(R)<7 and fmpz_mat([*R,a]).rank()>len(R):R.append(a);B.append(v)
        elif len(R)==7:
            extras.append((a,v))
            if len(extras)==3:break
    conv=fmpq_mat(R).solve(fmpq_mat(B));assert conv.rank()==n
    for a,v in extras:assert fmpq_mat([a])*conv==fmpq_mat([v])
    e=fmpq_mat(old['on_kernel'])*conv;rank=e.rank()
    result=dict(inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in files},cubic_order_matrix=rows,regular_predecessors=basis,
                regular_hardonly_kernel_dimension=n,coordinates_in_tabulated_regular_basis=[[str(q) for q in row] for row in conv.tolist()],
                corner_matrix=[[str(q) for q in row] for row in e.tolist()],corner_rank=rank,uncoupled_minimal_invisible=n-rank)
    (W/'B6-one-origin-hardonly.json').write_text(json.dumps(result,separators=(',',':'))+'\n');print(n,rank,basis,flush=True)
if __name__=='__main__':run()

