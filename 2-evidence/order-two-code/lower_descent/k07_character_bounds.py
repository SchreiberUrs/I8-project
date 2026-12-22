"""Recheck the memo's complete lowest-component domain and cubic form counts."""
import b5_extension_dimensions as b
import b5_character_audit as w
from b5_irrep_character import irrep
from functools import reduce
import json,time
root=b.root
def main():
    start=time.time();DR=irrep((5,3,1,1,1));D2R=irrep((7,3,1,1,1))
    fs3=w.symmetric(w.F,3)
    spaces={
      'k07_D2rho':(7,[D2R],0),
      'k07_Wrho':(7,[b.W,b.rho],1),
      'k07_DFrho':(7,[b.DF,b.rho],0),
      'k07_FDrho':(7,[b.fs[1],DR],0),
      'k07_F2rho':(7,[b.fs[2],b.rho],3),
      'm06_F3':(6,[fs3[3]],0),
      'm15_F2rho':(5,[b.V,b.fs[2],b.rho],103),
      'k16_Frho2':(6,[b.V,b.fs[1],b.er[2]],156),
      'k16_F2W':(6,[b.V,b.fs[2],b.W],30),
      'k16_F2DF':(6,[b.V,b.fs[2],b.DF],66),
      'equation_rho3':(7,[b.V,b.er[3]],65),
      'equation_FW_rho':(7,[b.V,b.fs[1],b.W,b.rho],87),
      'equation_FDF_rho':(7,[b.V,b.fs[1],b.DF,b.rho],166),
      'equation_F2Drho':(7,[b.V,b.fs[2],DR],66),
      'closure_Frho2':(8,[b.fs[1],b.er[2]],3),
      'closure_F2DF':(8,[b.fs[2],b.DF],0),
      'closure_F2W':(8,[b.fs[2],b.W],2)}
    result={}
    for key,(n,fields,expected) in spaces.items():
        result[key]=b.mult(n,reduce(w.multiply,fields));assert result[key]['dimension']==expected,(key,result[key])
        print(key,result[key],flush=True)
    # Odd parity and engineering degree exclude purely bosonic sectors.
    report={'status':'PASS_EXACT_CHARACTER_COUNTS','spaces':result,
      'engineering_dimension': '7/2 for k07; dim F=1, rho=3/2, W=2, D=1',
      'jet_assumption':'Classical independent on-shell irreducible symmetrized jets; nonlinear commutators reduce into higher field degree.',
      'cubic_k16_dimension':252,'cubic_m15_dimension':103,'cubic_equation_dimension':384,
      'caution':'Counts alone do not determine any differential or prove cohomology vanishing.',
      'seconds':time.time()-start}
    (root/'k07_character_bounds.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
