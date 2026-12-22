"""Describe the arithmetic runtime used for the native and rational checks."""
from A0010_Qgeom import fmpq_mpoly_ctx
from A0010_verify_matrix import controls,W
from replay_A0010 import digest
import importlib,sys,platform,json
from pathlib import Path
import flint,numpy
def main():
    controls()
    libs=Path(flint.__file__).resolve().parent.parent/'python_flint.libs'
    files={'python':Path(sys.executable),'native_jet':W/'A0010_jetllvm.dll'}
    for n in ('flint.types.fmpz','flint.types.fmpq','flint.types.fmpz_mpoly','flint.types.fmpq_mpoly','numpy._core._multiarray_umath'):
        mod=importlib.import_module(n);files[n]=Path(mod.__file__)
    for p in sorted(libs.glob('*.dll')):files[p.name]=p
    return dict(python=sys.version.split()[0],platform=platform.system(),machine=platform.machine(),
                python_flint=flint.__version__,flint=str(getattr(flint,'__FLINT_VERSION__','see binary digest')),
                numpy=numpy.__version__,sha256={n:digest(p) for n,p in files.items()})
if __name__=='__main__':print(json.dumps(main(),indent=2))
