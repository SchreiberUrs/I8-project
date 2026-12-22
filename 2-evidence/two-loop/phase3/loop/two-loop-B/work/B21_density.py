"""Exact supports and coordinate denominators for completed Hessians and open cubic tensors on the limiting fixture."""
import argparse
from fractions import Fraction as F
from B21_common import WORK,controls,record,json
def get(stem):return json.loads((WORK/('B21-'+stem+'.json')).read_bytes())
def has(stem):return (WORK/('B21-'+stem+'.json')).is_file()
def main(verify):
    controls();blocks={}
    def put(label,counts,capacities,masks,units):
        assert len(counts)==len(capacities) and all(0<=a<=b for a,b in zip(counts,capacities))
        blocks[label]=dict(nonzero=counts,possible=capacities,fraction=[str(F(a,b)) for a,b in zip(counts,capacities)],
                           masks=masks,basis=units)
    h=get('full-HH');put('pure_HH',h['positive_mask_nonzero_totals'],[127*66*66*i for i in (1,11,66)],127,'constant, eleven lower momentum directions, 66 symmetric quadratic directions')
    c=get('full-form-blocks');cf=c['positive_mask_nonzero_totals_CH0_CH1_CC1_CC2']
    caps=[165*66,11*165*66,11*165**2,66*165**2]
    put('pure_CH_and_CC',cf,[127*a for a in caps],127,'CH constant and linear, CC linear and symmetric quadratic; HC is the reverse variational transpose')
    c=get('pair-form-blocks')['all_mask_nonzeros_CH0_CH1_CC1_CC2']
    put('paired_CH_and_CC',c,[128*a for a in caps],128,'same polynomial directions on a background with both odd external particles')
    c=get('affine-spin')['nonzero_positive_mask_totals']
    put('pure_RS_RS',[c[0],sum(c[2:]),c[1]],[127*352**2,127*11*352**2,127*352**2],127,'constant, eleven linear coefficients, and a single separately evaluated reference momentum')
    c=get('ghost-operators-cjs');r=c['vector_kinetic_and_eleven_slopes'][1:]
    put('diffeomorphism_FP',[sum(a[1] for a in r),sum(sum(a[2:]) for a in r)],[127*121,127*11*121],127,'coefficient of k squared and all linear coefficients')
    r=c['susy_generator_and_flat_gamma_trace'][1:]
    put('local_SUSY_generator_and_spinor_FP',[sum(a[1] for a in r),sum(a[2] for a in r)],[127*352*32,127*32*32],127,'positive-mask zeroth-order SUSY generator and flat gamma-trace ghost')
    c=get('mixed-switches')['nonzeros_and_denominator_by_spinor_mask']
    put('single_spinor_form_RS',[sum(a[2] for a in c if a[0]==l) for l in range(2)],[128*330*352]*2,128,'one array per external gravitino, four-form slot before the exterior derivative, RS slot in Cartesian coordinates')
    if has('metric-spin-Hessian'):
        x=get('metric-spin-Hessian')['nonzero_constant_and_linear_by_leg']
        put('single_spinor_metric_RS',[u for c in x for u in c],[128*352*66*t for l in range(2) for t in (1,11)],128,
            'constant and eleven linear coefficients for each of the two independent external gravitini')
    if has('paired-HH'):
        c=get('paired-HH')['nonzero_constants_linears_quadratics']
        put('paired_HH_five_metric_masks',c,[32*66*66*n for n in (1,11,66)],32,'constant, linear and symmetric quadratic coefficients on precisely the centrally admissible masks')
    c=get('physical-cubic-pair')
    put('physical_H_C_RS_cubic',[sum(z) for z in c['cubic_component_nonzeros_by_leg_and_mask']],[c['all_open_positive_and_zero_mask_slots']//2]*2,128,
        'one endpoint tensor per physical gravitino, 66 by 330 by 352; the trace direction is independently evaluated')
    r=get('directed-fp-cubic-pair')['pure_and_paired_open_symbol_nonzeros']
    put('directed_C_spin_ghost_cubic',[sum(a[1] for a in r),sum(a[2] for a in r)],[128*330*32**2]*2,128,'pure and paired C-ghost-ghost flux coefficients')
    b=get('boson-hessian')['nonzero_totals']
    put('routed_pure_boson_Hessian',[b[z] for z in ('HH','CH','HC','CC')],[127*n for n in (66**2,165*66,66*165,165**2)],127,'one fixed routed momentum; order HH, CH, HC, CC')
    d=get('seven-density')
    put('four_form_Maxwell_density',[d['all_nonzeros'],d['full_matrix_nonzeros']],[d['total_density_entries'],330**2],128,'all subsets and the full seven-boson subset')
    print(record('coefficient-density',dict(blocks=blocks,convention='Fractions count nonzero rational entries over explicitly listed independent Cartesian slots. The reference-momentum support is a separate observable and is not added to polynomial support.'),verify),len(blocks),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

