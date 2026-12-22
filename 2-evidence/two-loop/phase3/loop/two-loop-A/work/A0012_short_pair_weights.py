"""Restore relative local action, propagator and determinant weights of the
two short bubbles for the same screened CS-long word. Common long graph
and external Gate A2 units intentionally factor out.
"""
from A0012_actual_fp_period import G,TRACK,sparse,unit
from fractions import Fraction as F
from itertools import combinations
from time import perf_counter
import json
def main():
    t=perf_counter();done=0
    for ids in combinations(range(11),4):
        i,*others=ids;c=sum(1<<j for j in others);f=c|(1<<i)
        for b in range(32):
            eps={b:1};out=G['q_even']({i:1},eps,{}, {c:1});a={}
            for (k,j),v in out.items():
                for ix,val in G['gamma'](k,{j:v}).items():a[ix]=a.get(ix,0)+val
            a={k:v for k,v in a.items() if v}
            expected={k:-F(v,12) for k,v in G['slash']({f:1},eps).items() if v}
            assert a==expected,(ids,b,a,expected);done+=1
    get=lambda q:json.loads((TRACK/('work/A0012-'+q+'.json')).read_bytes())
    pilot=get('mixed-response-pilot');assert pilot['inverse_symbol_check']=='1' and pilot['rref'][1][-1]=='1/4'
    A=F(get('signed-cs-word-0')['normal_residue']);B=F(get('actual-fp-period')['normal_projective_FP'])
    physical=A*F(1,4*81)**2;fp=B*F(1,12)**2
    assert fp/physical==F(1,146)
    # Quadratic background term in -1/2 Tr log K_RS versus +Tr log M_FP;
    # the two mixed orderings combine equally. Normalize the former's
    # determinant sign/weight to +1 for this shared two-end subgraph.
    combined=physical-2*fp
    assert combined/physical==F(72,73) and combined
    print(json.dumps(dict(flux_trace_column_checks=done,FP_flux_over_free_slash='-1/12',Pauli_over_RS_free='-1/4',
       RS_numerator_scale=81,raw_FP_over_RS=str(B/A),local_FP_over_RS=str(fp/physical),
       statistical_FP_over_RS=str(-2*fp/physical),pair_over_physical=str(combined/physical),
       signed_pair_in_common_physical_weight_units=str(combined),mod65537=int(combined.numerator*pow(combined.denominator,-1,65537)%65537),
       seconds=perf_counter()-t,scope='simple flat gamma-trace SUSY gauge, free variation d epsilon. Two bare short lines only; one Majorana loop or one complex commuting FP pair. Common physical determinant sign and factor, ten CS long vertices, common theta/CS normalizations and external six-charge/Gate units factored out.'),indent=2))
if __name__=='__main__':main()
