"""Integer residuals of the six-common relation on all normalized five-to-three sites."""
from minority_orbits import transform,np,hc,PAT
from minority_symbolic import relation
from fractions import Fraction as Q
from hashlib import sha256
from math import prod,factorial
import json,sys
def run(save):
    ref=hc.HERE/'five-three-ordinary-exact.json';r=json.loads(ref.read_bytes());p=hc.HERE/'two-color-harmonic-integers.npz'
    assert sha256(p.read_bytes()).hexdigest()==r['table_sha256']
    a=np.load(p)['table'].astype(str);a=np.array([int(x) for x in a.flat],dtype=object).reshape(a.shape)
    c,d,pin=relation(False);E=a@np.asarray(c+[-d],dtype=object);V,keys=transform(3);values=[]
    for (i,mode,t),K in r['support']:
        v=sum(int(V[o].astype(object)@E[i])*t**abs(j-3) for o,(k,j) in enumerate(keys) if list(k)==K and (j>=3 if mode=='upper' else j<=3))
        values.append(v)
    w=list(map(int,r['numerators']));q=Q(sum(s*v for s,v in zip(w,values)),int(r['denominator']));assert q==-80*d
    j=next(j for j,v in enumerate(values) if v);K=r['support'][j][1];fac=prod(factorial(k)*factorial(m-k) for m,k in zip(PAT,K))
    z=dict(five_three_sha256=sha256(ref.read_bytes()).hexdigest(),six_common_relation_sha256=pin,nonzero_residuals=sum(map(bool,values)),combined=str(q),example=dict(index=j,support=r['support'][j],divided_power=str(values[j]),fully_labelled=str(values[j]*fac)))
    if save:(hc.HERE/'rank-vanishing-control.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(z)
if __name__=='__main__':run('--save' in sys.argv)

