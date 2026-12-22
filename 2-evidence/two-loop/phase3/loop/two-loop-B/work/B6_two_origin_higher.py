"""Determine regular two-origin degree-three sections by explicit higher Taylor tests."""
from B6_two_origin_orders import W, json, np, table, flags, SG
from B5_soft_corner_exact import pred, add, det
from flint import fmpq_mat, fmpz_mat
from functools import cache
from itertools import combinations
from pathlib import Path
from hashlib import sha256

def hardmerge(z):
    labels = list(map(tuple, z.T.tolist()))
    values = [0, 0]
    for i, j in combinations(range(5), 2):
        fused = [add3(labels[i], labels[j])] + [labels[k] for k in range(5) if k not in (i, j)]
        u = pred(fused)
        coef = (-1)**(i+j)*det(labels[i], labels[j])
        for k in (0, 1):
            values[k] += coef*u[k]
    return values

def add3(x, y):
    return tuple(a+b for a,b in zip(x,y))

def symbol(z, v, hs, ws, depth):
    """All brackets have degree at most two, since just the two momentum rows vary."""
    terms = {}
    for h in set(hs):
        zero, plus, minus = (table(u,h) for u in (z,z+v,z-v))
        linear = plus-minus
        quadratic = plus+minus-2*zero
        assert not np.any(linear%2) and not np.any(quadratic%2)
        terms[h] = zero, linear//2, quadratic//2
    x = np.array(ws, dtype=int)
    a = np.zeros((depth+1,len(ws),len(SG)),dtype=object)
    a[0] = SG
    for i,h in enumerate(hs):
        b = np.zeros_like(a)
        for k in range(min(depth,2)+1):
            b[k:] += a[:depth+1-k]*terms[h][k][x[:,i]]
        a=b
    return fmpz_mat([[int(x) for x in row] for row in a.sum(axis=2)])

def rays(seed, dim):
    rng = np.random.default_rng(220319+seed)
    z = np.zeros((dim,5),np.int64)
    z[:2,:3] = [[3,0,-3],[0,3,-3]]
    v = np.zeros_like(z)
    for i in range(dim):
        pair = rng.integers(-3,4,2)
        target = v if i<2 else z
        target[i,:3] = -sum(pair)
        target[i,3:] = 3*pair
    return z,v

def qrows(m):
    return [[str(v) for v in r] for r in m.tolist()]

def run(shape):
    path = W/f'B6-two-origin-orders-{shape}.json'
    rec=json.loads(path.read_bytes())
    sh=rec['shape']
    hs=[sum(y>i for y in sh) for i in range(sh[0])]
    ws=rec['basis_words']
    ker=fmpz_mat([[int(x) for x in row] for row in rec['kernel']])
    base=fmpz_mat([[int(x) for x in row] for row in rec['values_on_kernel']])
    rows=base.tolist()
    tests=[]
    for degree in range(4,13):
        for s in range(18):
            z,v=rays(s,len(sh))
            mat=symbol(z,v,hs,ws,degree)*ker
            # Cubic single-leg order implies no longitudinal power below three
            # after polarization by exactly three auxiliary vectors over both legs.
            assert not any(x for row in mat.tolist()[:3] for x in row)
            a=mat.tolist()[degree]
            if fmpz_mat([*rows,a]).rank()>len(rows):
                rows.append(a)
                tests.append(dict(degree=degree,seed=s,values=list(map(str,a))))
            if len(rows)==ker.ncols():break
        if len(rows)==ker.ncols():break
    assert len(rows)==ker.ncols()
    out=dict(source_hash=sha256(path.read_bytes()).hexdigest(),script_hash=sha256(Path(__file__).read_bytes()).hexdigest(),shape=sh,minimal_rank=base.rank(),additional=tests,determinant=str(fmpz_mat(rows).det()))
    if shape=='883':
        # The basis receipt specifies a determining 10-point evaluation.
        basis=[];image=[]
        for s in rec['basis_certificate']['rows']:
            z,_=flags(7821+s,5,3)
            basis.append(symbol(z,z*0,hs,ws,0).tolist()[0])
            image.append(hardmerge(z))
        incoming=fmpq_mat(basis).solve(fmpq_mat(image))
        assert incoming.rank()==2
        for s in range(105,108):
            z,_=flags(7821+s,5,3)
            assert fmpq_mat(symbol(z,z*0,hs,ws,0))*incoming==fmpq_mat([hardmerge(z)])
        conditions=fmpq_mat(rec['order_matrix'])*incoming
        corners=fmpq_mat(list(rec['corners'].values()))*incoming
        out.update(hardonly_coordinates=qrows(incoming),hardonly_order_tests=qrows(conditions),hardonly_order_rank=conditions.rank(),hardonly_corner_values=qrows(corners))
    (W/f'B6-two-origin-higher-{shape}.json').write_text(json.dumps(out,indent=1)+'\n')
    print(shape,tests,out.get('hardonly_order_rank'),out.get('hardonly_corner_values'),flush=True)

if __name__=='__main__':
    for shape in ('883','8821'):run(shape)

