"""Combine returned soft read coordinates on the same eight sextic directions and initialized source."""
from B6_3111_result import W,P,mat,minor,json,np,sha256
from pathlib import Path
def run(include3111=True):
    A=W.parents[1]/'two-loop-A'/'work'
    B=json.loads((W/'B6-3321-global-minor.json').read_bytes())['normalized']
    G=json.loads((W/'B6-3321-GX-result-flag0.json').read_bytes())['normalized']
    b0,b1=[np.array([v,*r],np.int64) for v,r in zip(G,B)]
    a0=json.loads((A/'A0010-3330-reference-0.json').read_bytes())['normalized_ordered']
    b0A=json.loads((A/'A0010-3330-reference-1.json').read_bytes())['normalized_ordered'];assert a0==b0A
    assert not any(a0[:2]);a3=np.array([-36,*a0[2:]],np.int64)%P
    assert not np.any((2*b0+b1-4*a3)%P)
    aux=json.loads((A/'A0010-residual.json').read_bytes());coef=aux['coefficient_rows']
    expected=(2*b0+b1)%P;assert list(expected)==[(P-144)%P,0,P-6048,0,0,0,0,0,0]
    labs=['3321 compact 0','3321 compact 1','3330']+['3210 '+n for n in 'abcd']
    assert len(coef)==4 and len(coef[0])==9
    if str(aux['order'][0]).lower().startswith('gx'):aa=coef
    elif 'gx' in str(aux['order'][-1]).lower():aa=[[r[-1],*r[:-1]] for r in coef]
    else:raise ValueError(aux['order'])
    rows=[b0.tolist(),b1.tolist(),a3.tolist(),*aa]
    if include3111:
        x=json.loads((W/'B6-3111-result-flag0.json').read_bytes());rows+=[x['labelled'][x['chosen']]];labs+=['3111']
    lower=minor([r[1:] for r in rows]);aug=minor(rows)
    z=dict(prime=P,order=['GX']+[f'h{i}' for i in range(8)],labels=labs,matrix=rows,lower_minor=lower,augmented_minor=aug,mixed=expected.tolist())
    name='B6-all-minimal-modp.json' if include3111 else 'B6-joint-before-3111.json'
    (W/name).write_text(json.dumps(z,indent=1)+'\n');print(labs,lower,aug,expected.tolist())
if __name__=='__main__':
    import sys
    run(sys.argv[1:]!=['early'])

