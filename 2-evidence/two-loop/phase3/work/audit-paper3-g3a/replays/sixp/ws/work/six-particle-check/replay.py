"""Offline, serial replay. All paths for generated records are under this directory."""
import argparse,hashlib,json
from pathlib import Path
from fractions import Fraction as Q

HERE=Path(__file__).resolve().parent
FILES=[
    'BRIEF-six-particle-check.md','six_check.py','controls.py','normal_forms.py','ward_read.py',
    'tree_projection.py','lower_soft.py','classical_calibration.py','pin_sources.py','replay.py','source-hashes.json',
    '../two-loop-strategy/TWO-LOOP-STRATEGY.md','../two-loop-strategy/TWO-LOOP-PROOFS.md',
    '../two-loop-strategy/verify_six_wave_lift.py','../audit-two-loop-strategy/AUDIT-two-loop-strategy.md',
    '../audit-two-loop-strategy/audit_kinematics.py',
    '../../../I8/1-papers/src/order-two/appendices/superspace-theorem.tex',
    '../../../I8/2-evidence/order-two-code/replays/phase2-batch3.zip',
]
def digest(path):return hashlib.sha256((HERE/path).read_bytes()).hexdigest()
def json_file(name):return json.loads((HERE/name).read_text(encoding='utf-8-sig'))
def put(name,value):(HERE/name).write_text(json.dumps(value,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
def verify_or_record(record):
    primary=json_file('source-hashes.json')
    for name,meta in primary.items():
        if digest(name)!=meta['sha256']:raise ValueError('Changed primary source: '+name)
    pins={name:digest(name) for name in FILES}
    if record:put('input-hashes.json',pins)
    else:
        for k,v in json_file('input-hashes.json').items():
            if pins.get(k)!=v:raise ValueError('Changed calculation input: '+k)
        assert pins==json_file('input-hashes.json')

def compute():
    from six_check import run,LAM,TIL,matrix
    from classical_calibration import calibrate
    from controls import plethysm,gauge_check,clifford_check,cube_integrals,worldline,soft_check
    from tree_projection import sphere_cubic
    from lower_soft import cubic_from_five
    from ward_read import sphere_tensor,solve_classical,solve_iib,get_tests,dot
    k=run()
    first,second,r=calibrate()
    assert r==Q(3,10)
    assert plethysm(5)=={'0001000':1}
    assert plethysm(6)=={'0200000':1,'0000020':1,'0002000':2,'0100010':1}
    soft_check()
    clifford_check()
    gauge=gauge_check()
    m=worldline(matrix(LAM,TIL))
    assert m==Q(k['hexagon_cube'])
    a,b=cubic_from_five(0)
    assert (a,b)==cubic_from_five(3)==sphere_cubic()
    selector=Q(5,32)
    sphere=sphere_tensor(b+selector*a)
    assert solve_iib(0,sphere)==b+selector*a
    assert dot(get_tests('IIB')['Z'],sphere)==Q(5,8)
    d2,d3=Q(k['d2_over_pi4']),Q(k['d3_over_pi6'])
    c2=r*Q(1,96)**2
    c3=Q(k['KK_quartic_over_pi6'])
    moments=list(map(Q,k['hexagon_in_GW_basis']))
    branch_d=solve_classical(sphere)
    polys={'B2':(Q(20,3),branch_d-selector*Q(20,3)),
           'B3':tuple(12*2016*x for x in moments),
           'P2':(Q(20,3),solve_iib(2,sphere)-selector*Q(20,3)),
           'P3':(Q(4),solve_iib(3,sphere)-selector*4)}
    unit=(Q(k['GW_O1']),Q(k['GW_O2']))
    h=k['helicity']
    amps={n:(c2 if n[-1]=='2' else c3)*h*dot(p,unit) for n,p in polys.items()}
    assert amps['B3']==Q(k['KK_six_over_pi6'])
    diff2=amps['B2']-amps['P2']
    diff3=amps['B3']-amps['P3']
    result=105*diff3+diff2
    assert result==0
    # Independent source-sensitive 11D read from the neutral SU(8) four-form trace.
    # The unit R4-R4 pole contributes -(9/32) times the all-triple cubic.
    neutral_sphere=(24*4+Q(33,4)*a,Q(33,4)*b)
    pole=(Q(-9,8),Q(45,256))
    neutral_cl=tuple(x+(1/r-2)*y for x,y in zip(neutral_sphere,pole))
    ns_from_neutral=tuple(Q(2,63)*v for v in neutral_cl)
    assert ns_from_neutral==polys['B2']
    normalized=diff2/(d2*h*unit[1])
    assert normalized==diff3/(d3*h*unit[1])
    projection=solve_iib(2,sphere,1)-solve_iib(2,sphere)
    assert projection==Q(1,8)
    return {'verdict':'pass','amplitudes_in_units_of_pi_2g':{n:str(v) for n,v in amps.items()},
            'cubic_coefficients_in_units_of_h_cg':{n:list(map(str,p)) for n,p in polys.items()},
            'residuals_in_units_of_pi_2g':{'2':str(diff2),'3':str(diff3)},
            'test_over_pi6':str(result),'NS_coefficient_per_dg_h_O2':str(normalized),
            'pure_Z_coefficient_required_per_dg':str(normalized/projection),
            'calibration_A_H_and_ratio':list(map(str,(first,second,r))),
            'sphere_from_five_and_six':list(map(str,(a,b))),
            'circle_moments':list(map(str,cube_integrals())),'t8_ratio_and_frame_factor':list(map(str,gauge)),
            'kinematics_and_integrals':k}
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record',action='store_true',help='create new snapshot files intentionally')
    record=parser.parse_args().record
    verify_or_record(record)
    ans=compute()
    if record:put('exact-results.json',ans)
    elif ans!=json_file('exact-results.json'):raise ValueError('Result differs from the archived exact result')
    print(json.dumps(ans,indent=2))

