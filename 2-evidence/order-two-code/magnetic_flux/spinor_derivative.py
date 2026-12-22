"""Spin derivative and mixed curvature of a gamma-traceless gravitino curl.

The algorithms use the Witt chart of spectral_bottom and work at a normal
body point with vanishing gravitino value. The curl is an arbitrary mapping
from sorted tangent two-indices to an odd spinor polarization. The common
external odd label is stripped and linear terms are kept.
"""
from spectral_bottom import blocks, Q, flip, lower, up, sg
from torsion_section import anti, charge, quad, cache, combinations, Counter

def curl_get(curl, a, b):
    if a==b:
        return {}
    if a<b:
        return curl.get((a,b),{})
    return {i:-x for i,x in curl.get((b,a),{}).items()}

@cache
def mixed_bilinear(axes, occupation):
    result=Counter()
    for m,v in anti(tuple(axes),occupation).items():
        j,t=charge(m)
        result[j]+=t*v
    return {k:v for k,v in result.items() if v}

def spin_read(ix, spinor, parameter):
    return sum((p*c*parameter.get(k,0) for m,p in spinor.items()
                for k,c in mixed_bilinear(ix,m).items()),Q())

def lowered_read(ix, spinor, parameter):
    scale=1
    for a in ix:
        scale*=lower(a)
    return scale*spin_read(tuple(flip(a) for a in ix),spinor,parameter)

def flux_variation(curl, parameter):
    # Sum Gamma_[ab r_cd] over the six partitions with unit shuffle signs.
    result={}
    for I in combinations(range(11),4):
        val=Q()
        for a,b in combinations(I,2):
            c,d=(t for t in I if t not in (a,b))
            val+=sg((a,b,c,d))*lowered_read((a,b),curl_get(curl,c,d),parameter)
        if val:
            result[I]=val
    return result

def mixed_curvature(curl, parameter):
    # Return lower R_(1,1), omitting the one common scale. Index u is the coframe.
    R={}
    for u in range(11):
        for a,b in combinations(range(11),2):
            value=(lowered_read((a,),curl_get(curl,b,u),parameter)
                   -lowered_read((b,),curl_get(curl,a,u),parameter)
                   -lowered_read((u,),curl_get(curl,a,b),parameter))
            if value:
                R[u,a,b]=value
    return R

def gamma_trace(curl):
    result=Counter()
    for a in range(11):
        for b in range(11):
            for i,z in curl_get(curl,a,b).items():
                for m,v in anti((a,),i).items():
                    result[b,m]+=z*v
    return {i:v for i,v in result.items() if v}

def curvature_bianchi(curl,parameter):
    assert not gamma_trace(curl)
    delta_F=flux_variation(curl,parameter)
    equation=Counter()
    for (i,j),matrix in blocks(delta_F,Q(1,6)).items():
        for (a,b),v in matrix.items():
            if flip(a)<b:
                equation[flip(a),b]+=lower(a)*v*parameter.get(i,0)*parameter.get(j,0)
    tau={a:sum(v*parameter.get(i,0)*parameter.get(j,0) for (i,j),v in quad((a,)).items()) for a in range(11)}
    other=Counter()
    for (u,a,b),v in mixed_curvature(curl,parameter).items():
        other[a,b]+=tau[u]*v
    return equation,other

if __name__=='__main__':
    curl={(0,2):{3:Q(1)}};par={j:Q(((j*j+13*j+2)%11)-5) for j in range(32)}
    D,T=curvature_bianchi(curl,par)
    print(sorted(set(str(D[a]/T[a]) for a in set(D)|set(T) if T[a])))
    print([(a,str(v)) for a,v in D.items() if v and not T[a]][:3])
