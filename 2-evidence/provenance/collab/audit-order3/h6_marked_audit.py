"""Marked affine defect calculation. Only pure character and shear functions run."""
import sys
from pathlib import Path
from types import ModuleType
from zipfile import ZipFile
from h6_euler_audit import line_row

def load_math(name, member, archive):
    module=ModuleType(name)
    module.__file__=member
    sys.modules[name]=module
    exec(compile(archive.read(member),member,'exec'),module.__dict__)
    return module

def no_io(*args):
    raise RuntimeError('unexpected call to an archive I/O or unrelated routine')

def stub(name, **fields):
    mod=ModuleType(name)
    mod.__dict__.update(fields)
    sys.modules[name]=mod

def run():
    path=Path(__file__).resolve().parent.parent/'certificates/nine-leg-reference/nine-leg-reference-audit.zip'
    stub('measure',BASE=path.parent,save_json=no_io)
    stub('night_rank4_inputs',ROOT=path.parent)
    stub('night_plane_chains',sparse_rank=no_io)
    stub('night_mixed_planes',basis=no_io,diff=no_io)
    with ZipFile(path) as z:
        for name in ('night_mixed_invariants','night_shear','night_volume_geometry','night_volume_dimensions'):
            load_math(name,'project/'+name+'.py',z)
        geo=load_math('affine_geometry','project/work/second-night/affine_geometry.py',z)
        shear=load_math('affine_shear','project/work/second-night/affine_shear.py',z)
    rows=geo.pos()
    negative=sum((1 if (l+p)%2 else -1)*v for l,j,t,k,s,h,ds in rows for p,v in enumerate(ds) if l+p<0)
    bc=[]
    for l,j,t,k,s,h,ds in rows:
        p=-l
        if 0<p<=6 and ds[p]:
            a=shear.rank(k,p-1,s,h);b=shear.rank(k,p,s,h)
            assert a+b==ds[p]
            bc.append((a,b))
    line,primes,_=line_row(marked=True)
    ans=sum((1 if i%2==0 else -1)*v for i,v in enumerate(line))-negative+sum(a for a,b in bc)
    print(dict(line=line,negative=negative,adjacent_ranks=bc,defect=ans),flush=True)

if __name__=='__main__':
    run()
