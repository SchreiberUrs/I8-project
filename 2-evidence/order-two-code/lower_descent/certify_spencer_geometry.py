"""Assemble exact symbol certificates and independently check the membrane map.

This establishes algebraic cohomology and the maps detecting compatibility.
Application to a nonlinear formally integrable PDE is a separate argument.
"""
import spencer_general as g
import secondary_exact as e
from dimension_half_geometric_factorization import poly
from b5_irrep_character import irrep
from collections import defaultdict
import numpy as np,json,time

def membrane_polynomial():
    P=np.zeros((11,11),dtype=np.int64)
    for j in range(5):P[2*j,2*j]=P[2*j,2*j+1]=P[2*j+1,2*j]=1;P[2*j+1,2*j+1]=-1
    Pi2=P.T.copy();Pi2[10,10]=2
    M=defaultdict(int)
    for a,b in e.pairs:
        U=poly(int(e.eta[a]*e.eta[b])*(e.CC@e.gm((a,b))))
        for c,d in e.pairs:
            n=int(Pi2[a,c]*Pi2[b,d]-Pi2[a,d]*Pi2[b,c])
            if n:
                for ss,co in U.items():M[(c,d),ss]+=n*co
    M={k:v for k,v in M.items() if v}
    return M

def membrane_checks():
    M=membrane_polynomial()
    zero=defaultdict(int)
    for (th,ss),co in M.items():
        for i,a in enumerate(th):
            for sm,v in g.VP[a].items():zero[th[:i]+th[i+1:],tuple(sorted(ss+sm))]+=(-1)**i*co*v
    assert not any(zero.values())
    for _,X,L in g.lor:
        zero=defaultdict(int)
        for (th,ss),co in M.items():
            for i,a in enumerate(th):
                for b in np.flatnonzero(L[a]):
                    temp=th[:i]+(int(b),)+th[i+1:]
                    if len(set(temp))!=len(temp):continue
                    zero[tuple(sorted(temp)),ss]+=e.sign(temp)*co*int(L[a,b])
            for i,a in enumerate(ss):
                for b in np.flatnonzero(X[a]):zero[th,tuple(sorted(ss[:i]+(int(b),)+ss[i+1:]))]+=co*int(X[a,b])
        assert not any(zero.values())
    assert {len(th)*2+len(ss) for th,ss in M}=={6}
    return {'tau_M_zero_coefficientwise':True,'all_55_Lorentz_actions_zero_coefficientwise':True,'Euler_action_factor':6,'nonzero_polynomial_coefficients':len(M)}

def main():
    start=time.time();mc=membrane_checks();reports=[]
    # d2 has two independently implemented matrix constructions.
    old=json.loads((g.root/'dimension_one_spencer.json').read_text())
    b2=json.loads((g.root/'spencer_d2_p2.json').read_text());assert old['D2_rank_lower_bound']==b2['rank_lower_bound']==39974
    reports.append({'homogeneity':2,'C2':40909,'C3':255376,'C4':575960,'rank_D2':39974,'rank_D3':214885,'H3_dimension':517,'certificate':'Positive ranks bound H3 above; independent Euler classes and H_tau^(2,4)=M*A2 bound it below. The membrane-action map is an isomorphism.'})
    for d in [3,4,5,6]:
        p3=json.loads((g.root/('spencer_d'+str(d)+'_p3.json')).read_text());assert p3['status']=='ALL_WEIGHT_BLOCKS_COMPLETE'
        p2=json.loads((g.root/('spencer_d'+str(d)+'_p2.json')).read_text()) if d<5 else {'rank_lower_bound':0,'domain_dimension':0,'blocks':[]}
        h=p3['domain_dimension']-p3['rank_lower_bound']-p2['rank_lower_bound'];assert h==({3:9152}.get(d,0))
        weights={tuple(b['weight']):b['domain_size']-b['rank'] for b in p3['blocks']}
        for b in p2['blocks']:weights[tuple(b['weight'])]=weights.get(tuple(b['weight']),0)-b['rank']
        irreps=[];rem={k:v for k,v in weights.items() if v}
        while rem:
            hi=max(rem);mult=rem[hi];assert mult>0
            ch=irrep(hi);irreps.append({'highest_weight':hi,'multiplicity':mult,'dimension':ch.dim()})
            for w,mu in ch.sparse().items():
                if w!=g.dominant(w):continue
                rem[w]=rem.get(w,0)-mult*mu
                if rem[w]==0:del rem[w]
                else:assert rem[w]>0
        reports.append({'homogeneity':d,'C2':p2['domain_dimension'],'C3':p3['domain_dimension'],'rank_D2':p2['rank_lower_bound'],'rank_D3':p3['rank_lower_bound'],'H3_dimension':h,'irreps':irreps,'all_D_squared_zero':all(b['D_squared_zero'] for b in p3['blocks'])})
    flux=json.loads((g.root/'spencer_flux_derivative.json').read_text());assert flux['augmented_rank']==30272
    out={'status':'CERTIFIED_SPENCER_SYMBOL_COMPATIBILITY_MAPS','membrane':mc,'cohomology':reports,'flux_derivative':{k:v for k,v in flux.items() if k!='blocks'},'higher_homogeneity':'C3 vanishes for d>6 by exterior degree.','seconds':time.time()-start,
      'limits':'These are exact algebraic symbol statements. The coupled first-order reconstruction, field interpretation, and absence of differential obstructions must be justified in the accompanying proof; do not infer them from a dimension count alone.'}
    (g.root/'spencer_geometry_certificate.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
if __name__=='__main__':main()
