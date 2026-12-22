"""Gate A2 replay: exact component calibration and a filtered BV countermodel.
Only reads public archives; writes a receipt when --output is supplied.
"""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
from pathlib import Path
import ast, hashlib, importlib.util, io, json, sys, types, zipfile
HERE=Path(__file__).resolve().parent
PUBLIC=Path('I8/2-evidence/order-three-code/certificates.zip')  # AUDIT PATCH: absolute path on this device (only change)
spec=importlib.util.spec_from_file_location('clifford_bridge',HERE/'A2-clifford-lab.py')
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)

def sha(b):return hashlib.sha256(b).hexdigest()
def determinant(rows):
    a=[list(map(F,r)) for r in rows];out=F(1)
    for k in range(len(a)):
        p=next((i for i in range(k,len(a)) if a[i][k]),None)
        if p is None:return F(0)
        if p!=k:a[p],a[k]=a[k],a[p];out=-out
        pivot=a[k][k];out*=pivot
        for i in range(k+1,len(a)):
            z=a[i][k]/pivot
            for j in range(k+1,len(a)):a[i][j]-=z*a[k][j]
    return out

def archive_units(packet):
    nested=zipfile.ZipFile(io.BytesIO(packet.read('certificates/20261116T141606Z-seven-current.zip')))
    raw=nested.read('work/second-night/mixed_checks.py');tree=ast.parse(raw.decode('utf-8-sig'))
    selected=ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ('adapted','states','open_at')],type_ignores=[])
    helper=types.ModuleType('night_two_plane_density');helper.sg=c.sg
    old=sys.modules.get(helper.__name__);sys.modules[helper.__name__]=helper
    U=tuple(tuple(int(i==j) for i in range(5)) for j in range(5))
    add=lambda *xs:tuple(map(sum,zip(*xs)))
    ns=dict(F=F,combinations=combinations,lru_cache=lru_cache,U=U,det=determinant,
            dot=lambda a,b:sum(x*y for x,y in zip(a,b)),add=add,scale=lambda a,k:tuple(k*x for x in a))
    try:
        exec(compile(selected,'public:mixed_checks.py','exec'),ns)
        hs=[U[0],U[1],tuple(-x-y for x,y in zip(U[0],U[1]))]
        cube=ns['open_at']((0,1),hs,[U[2],U[3],U[4]],set(),False)[4]
        hs=list(U[:4])+[tuple(-sum(x) for x in zip(*U[:4]))]
        quintic=ns['open_at']((0,1,2,3),hs,[U[1],U[2],U[3],U[0],U[4]],set(range(4)),False)[4]
        assert cube==-1 and quintic==-1
    finally:
        if old is None:sys.modules.pop(helper.__name__,None)
        else:sys.modules[helper.__name__]=old
    return dict(cubic_all_form=str(cube),quintic_four_odd=str(quintic),source_sha256=sha(raw))

def toy_bv_certificate():
    # Exponents (x,y,c*,x*,y*,c); last three are exterior variables.
    # Ghost weights (0,0,-2,-1,-1,1); engineering weights (2,1,-6,0,1,8).
    bases={0:[],1:[]}
    for a,b,z in product(range(11),repeat=3):
      for ax,ay,g in product(range(2),repeat=3):
        m=(a,b,z,ax,ay,g)
        if sum(m)>10 or 2*a+b-6*z+ay+8*g!=20:continue
        gh=-2*z-ax-ay+g
        if gh in bases:bases[gh].append(m)
    rows={m:i for i,m in enumerate(bases[1])};images=set()
    for a,b,z,ax,ay,g in bases[0]:
        if ay:
            target=(a,b+1,z,ax,0,g)
            assert target in rows and target[1]>0
            images.add(target)
    source=(6,0,0,0,0,1)
    assert source in rows and source not in images
    # Every nonzero column has exactly one distinct nonzero entry +/-1.
    return dict(scope='Counterexample to the inference from reduced feasibility, NOT a CJS anomaly',
                S0='y^2/2',S1='x^4',S2='x* c x^3',source='4 c x^6',
                arity=7,relative_weight=18,cutoff=10,
                source_space_dimension=len(bases[1]),primitive_space_dimension=len(bases[0]),
                differential_rank=len(images),augmented_rank=len(images)+1,
                exact_dual='coefficient of c x^6; kills y d/d(y*) B for every polynomial B',dual_source=4)

def main():
    for a in range(11):
      for b in range(11):
       for m in range(32):
        got=c.spinadd((1,c.gamma(a,c.gamma(b,{m:1}))),(1,c.gamma(b,c.gamma(a,{m:1}))))
        assert got==({m:2} if c.dual(a)==b else {})
    for a in range(12):
      for b in range(12):
        assert c.sg(1<<a,1<<b)==(-1 if a>b else 1)
    top=c.check_top_actions();_,D5=c.quintic_characteristic_bridge()
    cubic_norm,D3six,support=c.cubic_bridge();DCS,CS,support_cs=c.cubic_cs_bridge()
    hs=[{0:1},{1:1},{0:-1,1:-1}];vac=[{14:1},{13:-1},{14:-1}]
    D3=c.restored_fourcreator_read(hs,vac,[('h',6),('h',2),('h',7)],[1,5,1])
    D3cs=c.restored_fourcreator_read(hs,vac,[('c',(6,7,8)),('c',(5,2,3)),('c',(4,9,10))],[0,4,3])
    D3hcc=c.restored_fourcreator_read(hs,vac,[('h',6),('c',(2,3,4)),('c',(7,8,9))],[1,6,0])
    EH=c.eh_vertex(hs,[{6:1},{2:1},{7:1}]);K=c.eh_vertex([{0:1,5:1},{0:-1,5:-1}],[{1:1},{6:1}])
    assert (D5,cubic_norm,D3six,D3,D3cs,D3hcc,EH,K)==(-2,1,-4,4,-8,8,F(-1,2),1)
    g0=EH/D3
    HCC=c.hcc_action_read()
    assert g0*D3cs==CS==1 and g0*D3hcc==HCC==-1
    traces=c.characteristic_read();assert traces==(8,0,-1,F(-1,2))
    # In the GSS magnetic convention CFF/6 and CX8 have the same physical sign.
    # GPW eqs (2.2),(2.4),(2.7): R4=a, raw CX8=+384 a after C -> -C.
    # K4=Pol(t8t8 R4)/192, t0=1; therefore lambda0=1/2, k/alpha=1/2.
    pole=c.fourpoint_pole_bridge()
    assert pole==dict(s=2,t8=64,K4=32,cubic_current_test=-2,einstein_residue=-8,reference_residue=-8,t0=1)
    lambda0=F(1,2);t0=pole['t0'];k_over_kappa=traces[3]/D5
    sigma=k_over_kappa/lambda0
    edge,anti=c.edge_bridge();assert edge==-8 and anti==(0,({}, {14:F(-1,2)}))
    reverse_edge=c.reverse_edge_bridge();assert reverse_edge==edge
    slope=F(-1,4);xi=edge*slope
    mu=xi*(sigma*t0)**3/g0
    assert (g0,k_over_kappa,sigma,xi,mu)==(F(-1,8),F(1,4),F(1,2),2,-2)
    with zipfile.ZipFile(PUBLIC) as packet:
        units=archive_units(packet)
        d2=zipfile.ZipFile(io.BytesIO(packet.read('certificates/order3-diagnostics/D2-audit.zip')))
        name=next(n for n in d2.namelist() if n.endswith('d2-source-only-dual.json'))
        data=json.loads(d2.read(name));A=int(data['value'])
        assert A%1009==950 and sha(str(A).encode())=='c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1'
    result=dict(scope='Exact normalization in the explicit Gate A2 charge-volume convention; detector descent remains conditional on the truncated BV obstruction',
      clifford_checks=3872,top_charge_checks=top,exterior_basis_checks=144,archive_unit_checks=units,
      quintic_metric_read=str(D5),quintic_project_oriented_metric_read=str(-D5),
      characteristic_trace=list(map(str,traces)),cubic_metric_read=str(D3),einstein_cubic=str(EH),
      cubic_cs_read=str(D3cs),cs_action_read=str(CS),cubic_hcc_read=str(D3hcc),hcc_action_read=str(HCC),
      fourpoint_pole={k:str(v) for k,v in pole.items()},lambda0=str(lambda0),t0=str(t0),k_over_kappa=str(k_over_kappa),sigma=str(sigma),g0=str(g0),
      edge_read=str(edge),reverse_edge_read=str(reverse_edge),slope_conversion=str(slope),xi=str(xi),mu=str(mu),
      cancellation_ell11_18_coefficient=str(-mu*F(1,384)**3),
      cancellation_pi6_lp18_coefficient=str(-mu*F(1,96)**3),
      cancellation_hbar2_kappa4_over_pi10_coefficient=str(-mu*F(1,14495514624)),
      source_integer=str(A),physical_per_unit_alpha_cubed=str(mu*A),
      source_sha256=sha(str(A).encode()),source_mod1009=A%1009,
      toy_bv=toy_bv_certificate(),
      hashes={str(p.name):sha(p.read_bytes()) for p in [HERE/'A2-clifford-lab.py',Path(__file__),PUBLIC]})
    encoded=json.dumps(result,indent=2)+'\n'
    if '--output' in sys.argv:
        p=Path(sys.argv[sys.argv.index('--output')+1]).resolve()
        if p.parent!=HERE:raise ValueError('receipt must stay in gateA')
        p.write_text(encoded,encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ('source_integer','physical_per_unit_alpha_cubed')},indent=2))
if __name__=='__main__':main()
