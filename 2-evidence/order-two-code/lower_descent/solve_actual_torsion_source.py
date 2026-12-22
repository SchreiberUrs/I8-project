"""Solve J(t)+tau(g22)=-R14 for a supplied actual source polynomial.

Uses all quadratic vector torsions; conventional freedom is not fixed.
Also tests whether the source is already a pure tau boundary.
"""
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as F
from pathlib import Path
import json,time,sys
import spencer_general as g
from dimension_half_geometric_factorization import weight
from certify_spencer_geometry import membrane_polynomial
from fourform_koszul_homotopies import tau_column
from affine_source_solver import solve
root=Path(__file__).parent

def torsion_column(a,ss,M):
    out=defaultdict(F)
    for (th,tt),co in M.items():
        if a not in th:continue
        i=th.index(a);out[th[:i]+th[i+1:],tuple(sorted(ss+tt))]+=(-1)**i*co
    return {k:v for k,v in out.items() if v}

def main():
    path=Path(sys.argv[1]);data=json.loads(path.read_text());assert data['tau_R14_zero_exact'];start=time.time()
    src={((a,),tuple(mon)):-F(co) for a,mon,co in data['R14']};assert src,'Choose a nonzero actual source'
    groups=defaultdict(dict)
    for (th,ss),co in src.items():groups[tuple(g.VW[th[0]][i]+weight(ss)[i] for i in range(5))][th,ss]=co
    labels={w:[] for w in groups};cols={w:[] for w in groups};M=membrane_polynomial()
    for th in combinations(range(11),2):
        for ss in combinations_with_replacement(range(32),2):
            sw=weight(ss);w=tuple(g.VW[th[0]][i]+g.VW[th[1]][i]+sw[i] for i in range(5))
            if w in groups:cols[w].append(tau_column((th,ss)));labels[w].append(('g22',th,ss))
    taucounts={w:len(v) for w,v in cols.items()}
    for a in range(11):
        for ss in combinations_with_replacement(range(32),2):
            sw=weight(ss);w=tuple(sw[i]-g.VW[a][i] for i in range(5))
            if w in groups:cols[w].append(torsion_column(a,ss,M));labels[w].append(('torsion',a,ss))
    results=[];torsion=[];g22=[]
    for w,S in groups.items():
        pure=solve(cols[w][:taucounts[w]],S);both=solve(cols[w],S);assert both['in_image'],('J+tau failed',w)
        for j,co in both['coordinates'].items():
            kind,k,mon=labels[w][j]
            (torsion if kind=='torsion' else g22).append([k,list(mon),str(co)])
        result={'weight':w,'source_terms':len(S),'tau_columns':taucounts[w],'torsion_columns':len(cols[w])-taucounts[w],
          'pure_tau_boundary':pure['in_image'],'solution_rank':both['rank'],'solution_terms':len(both['coordinates'])}
        if not pure['in_image']:result.update(nonboundary_dual=[[list(k[0]),list(k[1]),str(v)] for k,v in pure['dual_obstruction'].items()],nonboundary_pairing=str(pure['value']))
        results.append(result);print('actual torsion solve',w,result['pure_tau_boundary'],time.time()-start,flush=True)
    report={'status':'PASS_ACTUAL_TORSION_AND_G22_RECONSTRUCTION','input':path.name,'blocks':results,'torsion':torsion,'g22':g22,
      'nonzero_torsion_class_required':any(not v['pure_tau_boundary'] for v in results),
      'seconds':time.time()-start,'scope':'Actual supplied source, all polynomial coefficients; conventional representative unfixed; same specialized input limitation as source; membrane M uses recorded normalization.'}
    path.with_name(path.stem+'_solution.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items() if k not in ['blocks','torsion','g22']},flush=True)

if __name__=='__main__':main()
