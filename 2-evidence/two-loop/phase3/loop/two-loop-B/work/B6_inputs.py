"""Hash the exact physical coefficients and the project-local source modules used by the B6 reads."""
from A0010_sew import arc,V,M
from B6_3111_all import gp
from B6_gx_absolute import T
from B6_Q_dual_contacts import S
from B6_split_to_unit import read3111
from B6_3111_wall import A
from pathlib import Path
from hashlib import sha256
import json,sys
W=Path(__file__).resolve().parent
def run():
    paths=set()
    for name in ['five-gram-solution.json','five-final-injection.json','five-pure-bose.json','five-spin-basis.json',*(f'five-chain-basis-{j}.json' for j in (2,3,4))]:
        paths.add(Path(V.V.root if name in ('five-gram-solution.json','five-final-injection.json') else V.J.root)/name)
    paths.add(W.parents[2]/'work/two-loop/chi9-seven/SEXTIC-HOMOGENEOUS-KERNEL.json')
    paths.update([A/'A0010-gxwall.json',A/'A0010_gxwall.py',W/'B6-A-snapshot.json',W/'B6-A-supplement.json',W/'B6-A-native.json'])
    roots=[W,arc,Path(M.m.af.__file__).parent]
    for mod in tuple(sys.modules.values()):
        fn=getattr(mod,'__file__',None)
        if fn:
            p=Path(fn).resolve()
            if p.suffix=='.py' and any(p.is_relative_to(r) for r in roots):paths.add(p)
    obj={str(p):sha256(p.read_bytes()).hexdigest() for p in sorted(paths)}
    (W/'B6-physical-inputs.json').write_text(json.dumps(obj,indent=1)+'\n');print(len(obj))
if __name__=='__main__':run()
