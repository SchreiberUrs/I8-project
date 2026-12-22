"""Optional serial characteristic-zero reconstruction of the ten-read fill.
Uses the archived rational contact evaluator as a second implementation of the
archived modular roots. Set --flint-dir to a Python environment containing the
python-flint 0.9.0 wheel if it is not on the path. Runs keep all output here.
--limit counts newly evaluated roots. --recheck recomputes saved roots in memory.
"""
import argparse
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import file_digest
from io import StringIO
import json
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
LOOP = HERE.parents[1]/"loop"
A = LOOP/"two-loop-A/work"
B = LOOP/"two-loop-B/work"
ROOTS = HERE/"audit-higher-roots.json"
NEXT = ROOTS.with_suffix(".next")
P = 65537

def hashed(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()

def commit_checkpoint():
    # A sync client or a read-only progress monitor may briefly hold the target
    # without Windows' FILE_SHARE_DELETE. Keep the previous checkpoint valid.
    for attempts_left in reversed(range(40)):
        try:
            os.replace(NEXT, ROOTS)
            return
        except PermissionError as error:
            if error.winerror not in (5, 32, 33) or not attempts_left:
                raise
            time.sleep(1)


def reduce_q(x):
    return x.numerator*pow(x.denominator,-1,P)%P

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--flint-dir",type=Path)
    p.add_argument("--limit",type=int,default=90)
    p.add_argument("--recheck",action="store_true")
    opt = p.parse_args()
    if opt.limit < 1:
        p.error("positive limit required")
    for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
        os.environ[name] = "1"
    sys.dont_write_bytecode = True
    if opt.flint_dir:
        sys.path.insert(0,str(opt.flint_dir.resolve()))
    sys.path[:0] = [str(A),str(B)]
    seen = {A/"A0010-runtime.json", B/"A0010_jetllvm.dll", B/"B6_orbit_native.dll"}
    def guard(event,args):
        if event == "open":
            name,mode,flags = args
            if not isinstance(name,(str,bytes)):
                return
            path = Path(os.fsdecode(name)).resolve()
            if flags & (os.O_WRONLY|os.O_RDWR|os.O_CREAT|os.O_TRUNC|os.O_APPEND):
                if path != NEXT:
                    raise PermissionError(path)
            elif path.is_relative_to(BASE) and not path.is_relative_to(HERE) and path.is_file() and path.suffix != ".pyc":
                seen.add(path)
        if event == "os.rename" and (Path(args[0]).resolve(),Path(args[1]).resolve()) != (NEXT,ROOTS):
            raise PermissionError(args)
    sys.addaudithook(guard)
    import A0011_velocity_source as source
    import flint
    import numpy as np
    from flint.types import fmpz, fmpq
    import numpy._core._multiarray_umath as multi
    stamp = json.loads((A/"A0010-runtime.json").read_bytes())
    local_runtime = {"native_jet":B/"A0010_jetllvm.dll","flint.types.fmpz":Path(fmpz.__file__),
                     "flint.types.fmpq":Path(fmpq.__file__),"numpy._core._multiarray_umath":Path(multi.__file__)}
    for lib in (Path(flint.__file__).resolve().parents[1]/"python_flint.libs").glob("*.dll"):
        local_runtime[lib.name] = lib
    assert flint.__version__ == stamp["python_flint"] and np.__version__ == stamp["numpy"]
    for key,path in local_runtime.items():
        assert hashed(path) == stamp["sha256"][key],path
    state = json.loads(ROOTS.read_bytes()) if ROOTS.exists() else {"roots":{},"input_sha256":{}}
    for name,h in state["input_sha256"].items():
        assert hashed(BASE/name) == h,name
    count = 0
    for j in (4,5,6):
        raw = json.loads((A/f"A0011-higher-3321-k1-B0-mark{j}.json").read_bytes())["values"]
        ordered = sorted(raw,key=lambda s: (s != "1/0",tuple(map(int,s.split("/")))))
        for key in ordered:
            name = f"{j}/{key}"
            if (name in state["roots"]) != opt.recheck:
                continue
            t,i = map(int,key.split("/"))
            record = raw[key]
            start = time.perf_counter()
            with redirect_stdout(StringIO()):
                terms = source.contact(j,i,t,record["angular_direction"])
            vector = [sum(map(Q,col)) for col in zip(*terms,strict=True)]
            assert list(map(reduce_q,vector)) == record["contact"],(name,vector,record["contact"])
            result = list(map(str,vector))
            if opt.recheck:
                assert result == state["roots"][name]
            else:
                state["roots"][name] = result
                for mod in list(sys.modules.values()):
                    if getattr(mod,"__file__",None):
                        path = Path(mod.__file__).resolve()
                        if path.is_relative_to(BASE) and not path.is_relative_to(HERE) and path.is_file():
                            seen.add(path)
                for path in sorted(seen.copy()):
                    rel = path.relative_to(BASE).as_posix()
                    if rel not in state["input_sha256"]:
                        state["input_sha256"][rel] = hashed(path)
                NEXT.write_text(json.dumps(state,sort_keys=True,indent=1)+"\n", encoding="utf-8")
                commit_checkpoint()
            print(f"{name} matched all nine field entries in {time.perf_counter()-start:.2f}s",flush=True)
            count += 1
            if count == opt.limit:
                return

if __name__ == "__main__":
    main()
