"""Sign and multiplier-exchange test on a genuine free CJS three-form subsector.

Only modes depending on t,x^1 are used. q=A_123 and r=A_145 are longitudinal
components, with independent primary two-form ghosts in slots 23 and 45.
Spatial de Rham ghost-for-ghost variations of these two slots vanish here.
Formal Fourier exponents give exact integer coefficients without integration.
"""
from collections import Counter
from random import Random
import json


def combine(*pieces):
    out=Counter()
    for scale,poly in pieces:
        for mode,val in poly.items():out[mode]+=scale*val
    return {i:x for i,x in out.items() if x}


def mul(*parts):
    out={(0,0):1}
    for part in parts:
        v=Counter()
        for (t,x),a in out.items():
            for (s,y),b in part.items():v[t+s,x+y]+=a*b
        out={i:x for i,x in v.items() if x}
    return out


def deriv(poly,axis,power=1):
    return {i:x*i[axis]**power for i,x in poly.items() if i[axis]**power}


def test():
    rng=Random(180016)
    modes=[(i,j) for i in range(-2,3) for j in range(-2,3) if i or j]
    tests=0
    seen=Counter()
    examples=[]
    for fpower in (1,2,3,4):
        for spatial_order in (0,2,9,18):
            for trial in range(3):
                q,la,lb,ca,cb=[{i:rng.choice((-2,-1,1,2)) for i in rng.sample(modes,12)} for _ in range(5)]
                # With delta={Omega,-}, Omega=-int p dc, take lambda=-C_t:
                # delta q=dc, delta lambda=-dot c, p=dot q + d lambda.
                p=combine((1,deriv(q,0)),(1,deriv(la,1)))
                Q=deriv(q,1,spatial_order)
                f=mul(*([Q]*fpower));df=combine((fpower,mul(*([Q]*(fpower-1)))))
                a=combine((-1,mul(df,deriv(p,1,spatial_order),cb)))
                b_lapse=mul(df,deriv(la,1,spatial_order+1),cb)
                b_other=combine((-1,mul(df,deriv(ca,1,spatial_order+1),lb)))
                lifted=combine((-1,a),(-1,b_lapse),(-1,b_other))
                sb=combine((-1,mul(deriv(cb,0),f)),(1,mul(lb,df,deriv(ca,1,spatial_order+1))))
                assert combine((1,lifted),(-1,sb))==deriv(mul(f,cb),0)
                assert lifted.get((0,0),0)==sb.get((0,0),0)
                for name,z in [('conservation',a),('multiplier_alpha',b_lapse),('multiplier_beta',b_other),('ordinary_boundary',sb)]:
                    seen[name]+=bool(z.get((0,0),0))
                if trial==0 and fpower==2:
                    examples.append([spatial_order,*[z.get((0,0),0) for z in [a,b_lapse,b_other,lifted,sb]]])
                tests+=1
    assert tests==48 and min(seen.values())>tests//2
    return dict(density_identities=tests,genuine_nonzero_integrated_components=seen,
                examples_order_time_row_alpha_beta_lifted_ordinary=examples,
                density_difference='d_t(f(partial_1^j q) c_beta)',
                normalized_obstruction_check='Independent released normalization is in A0018-detector.json.')


if __name__=='__main__':print(json.dumps(test(),indent=2))
