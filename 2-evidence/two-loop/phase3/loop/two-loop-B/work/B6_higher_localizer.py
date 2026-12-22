"""Test individual B soft types on the invisible kernels of the longitudinal minimal charts."""
from B6_one_origin_higher import W,json,np,sha256,Hook,table,nmod_mat,Path,P
from B6_two_origin_higher import symbol,rays
from flint import fmpz_mat

def independent(rows,mod=0):
    out=[]
    for row in rows:
        rank=nmod_mat(out+[row],mod).rank() if mod else fmpz_mat(out+[row]).rank()
        if rank>len(out):out.append(row)
    return out

def one():
    inputs=[W/'B5-one-soft-hook.json',W/'B6-one-origin-exact-orders.json',W/'B6-one-origin-complete.json']
    ws=json.loads(inputs[0].read_bytes())['words'];r=json.loads(inputs[1].read_bytes())
    ker=np.array([[int(x)%P for x in row] for row in r['kernel']],np.int64).T
    base=independent([[int(x)%P for x in row] for row in r['on_kernel']],P)
    minimal=list(base);f=Hook(6)
    exact_family=[]
    added=[]
    # Polarize the first auxiliary row on labels 0,1 and put the second on 2.
    # Each word has degrees (2,1) in the two auxiliary rows. Subtracting
    # the two unmixed terms singles out the weight (1,1,1), exactly.
    pol=[((1,1,0),(0,0,1)),((1,0,0),(0,0,1)),((0,1,0),(0,0,1))]
    for seed in range(24):
        u,v,w=[table(f,ws,seed,7,aux) for aux in pol]
        mat=(u-v-w)@ker%P
        assert not np.any(mat[:6]) and nmod_mat([*minimal,mat[6].tolist()],P).rank()==4
        row=mat[7].tolist()
        if nmod_mat([*exact_family,row],P).rank()>len(exact_family):exact_family.append(row)
        if nmod_mat([*base,row],P).rank()>len(base):
            base.append(row);added.append(dict(seed=seed,values=row))
        # Preserve the upper bound six for this first higher local family.
        if len(base)==7 and len(exact_family)==6:break
    out=dict(prime=P,additional=added,higher_only_rank_lower_bound=len(exact_family),higher_only_rows=exact_family,augmented_rank_lower_bound=len(base),minor=int(nmod_mat(base,P).det()) if len(base)==7 else None)
    out['inputs']={p.name:sha256(p.read_bytes()).hexdigest() for p in [*inputs,W/'B6_one_origin_higher.py',Path(__file__)]}
    (W/'B6-higher-3111-localizer.json').write_text(json.dumps(out,indent=1)+'\n')
    print('3111',out['additional'],out['higher_only_rank_lower_bound'],out['minor'],flush=True)

def two(shape):
    path=W/f'B6-two-origin-orders-{shape}.json';r=json.loads(path.read_bytes());ws=r['basis_words'];sh=r['shape']
    hs=[sum(y>i for y in sh) for i in range(sh[0])]
    ker=fmpz_mat([[int(x) for x in row] for row in r['kernel']])
    base=independent([[int(x) for x in row] for row in r['values_on_kernel']]);added=[];higher=[]
    minimal=list(base)
    def get(seed,scale):
        z,v=rays(seed,len(sh))
        if len(sh)==4:
            z[2,:3]=-1;z[2,3:]=[3,0];z[3,:3]=-1;z[3,3:]=[0,3]
            return symbol(z,v,hs,ws,4)*ker
        z[2,:3]=-(1+scale);z[2,3:]=[3,3*scale]
        return symbol(z,v,hs,ws,4)*ker
    for s in range(20):
        if len(sh)==3:
            vals=[get(s,k) for k in (0,1,-1,2)]
            m=-3*vals[0]+6*vals[1]-2*vals[2]-vals[3]
        else:m=get(s,0)
        rows=m.tolist()
        assert not any(x for row in rows[:3] for x in row)
        assert len(independent([*minimal,rows[3]]))==len(minimal)
        row=rows[4]
        if len(independent([*higher,row]))>len(higher):higher.append(row)
        if len(independent([*base,row]))>len(base):
            base.append(row);added.append(dict(seed=s,values=list(map(str,row))))
        if len(base)==ker.ncols() and len(higher)>=2:break
    out=dict(shape=sh,higher_rank_lower_bound=len(higher),augmented_rank_lower_bound=len(base),additional=added,minor=str(fmpz_mat(base).det()) if len(base)==ker.ncols() else None)
    out['inputs']={p.name:sha256(p.read_bytes()).hexdigest() for p in [path,Path(__file__),W/'B6_two_origin_higher.py']}
    (W/f'B6-higher-3321-localizer-{shape}.json').write_text(json.dumps(out,indent=1)+'\n')
    print('3321',shape,out,flush=True)

if __name__=='__main__':
    import sys
    for job in sys.argv[1:] or ('883','8821','3111'):
        if job=='3111':one()
        else:two(job)


