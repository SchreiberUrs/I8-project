"""Locate the single missing component of the first higher B jets in each regular chart."""
from B6_two_origin_higher import W,json,np,symbol,rays,fmpq_mat,fmpz_mat,Path,sha256
from B6_one_origin_exact_orders import primitive
def run():
    paths=[W/n for n in ('B6-higher-3111-determining.json','B6-one-origin-higher.json','B6-two-origin-orders-883.json','B6-higher-3321-localizer-883.json','B6-two-origin-higher-883.json')]
    d,extra,old,low,high=[json.loads(p.read_bytes()) for p in paths]
    U=d['invisible_kernel'][0];P=extra['prime']
    witness=[(z['seed'],sum(x*y for x,y in zip(z['row'],U))%P) for z in extra['additional']]
    assert any(t for s,t in witness)
    ker=fmpz_mat([[int(x) for x in row] for row in old['kernel']])
    rows=[[int(x) for x in row] for row in old['values_on_kernel']]
    rows.extend([list(map(int,t['values'])) for t in low['additional']])
    z,n=fmpz_mat(rows).nullspace();assert n==1
    u=primitive([z[i,0] for i in range(5)])
    hf=fmpq_mat(high['hardonly_coordinates'])
    piv=[]
    for i in range(ker.nrows()):
        if fmpz_mat([ker.tolist()[j] for j in piv+[i]]).rank()>len(piv):piv.append(i)
    G=fmpq_mat([ker.tolist()[j] for j in piv]).solve(fmpq_mat([hf.tolist()[j] for j in piv]))
    assert fmpq_mat(ker)*G==hf
    wc=fmpq_mat([[7],[-12]])
    prec=fmpq_mat(rows)*G*wc
    assert not any(prec.tolist()[i][0] for i in (0,1))
    samples=[];hs=(3,3,3,2,2,2,2,2)
    for s in range(20):
        z,v=rays(s,3);z[2,:3]=-1;z[2,3:]=[3,0]
        a=(symbol(z,v,hs,old['basis_words'],4)*ker).tolist()[4]
        value=sum(x*y for x,y in zip(a,u))
        if value:
            # A single directional t^4 at auxiliary weight (3,0) cannot
            # contain the (0,4) term: Sym4 of E contains no hard sign.
            samples.append(dict(seed=s,value=str(value),regular_row=list(map(str,a))));break
    assert samples
    out=dict(one_origin_other_weight_modular=witness,prime=P,two_origin_unseen=u,two_origin_high_slot=samples,hardonly_minimal_kernel_coefficients=[7,-12],hardonly_on_minimal_and_higher_B=[str(x) for x in prec],inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in [*paths,Path(__file__)]})
    (W/'B6-higher-last.json').write_text(json.dumps(out,indent=1)+'\n')
    print(out,flush=True)
if __name__=='__main__':run()

