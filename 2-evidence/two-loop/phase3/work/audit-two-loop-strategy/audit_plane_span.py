"""Audit B9's 262-dimensional plane-boundary span, on its specified transported chart.

Default: verify the saved evaluation matrix, the exact signed reference column,
its full-rank minor, and all 262 equations on the released mixed target.
--generate/--recheck: use B9's physical single-pair tensors and independently
combine them by a hafnian recursion for each of the certified local recipes.
"""
import argparse
from fractions import Fraction as Q
import gzip
from hashlib import file_digest
from itertools import combinations, combinations_with_replacement
import json
import os
from pathlib import Path
import sys
from zipfile import ZipFile
from audit_evidence import AUDIT, B, P, RELEASE, read

ROOT = AUDIT.parents[2]
CACHE = AUDIT/"audit-plane-span.json.gz"
CERT = RELEASE/"2-evidence/provenance/collab/certificates"
D2 = CERT/"order3-diagnostics/D2-audit.zip"
D9 = CERT/"order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip"


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def mod(x, p=P):
    q = Q(x)
    return q.numerator*pow(q.denominator,-1,p)%p


def build(flint_dir, recheck):
    for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k] = "1"
    if flint_dir:
        sys.path.insert(0, str(flint_dir.resolve()))
    sys.path.insert(0, str(B))
    files = set()
    write = os.O_WRONLY|os.O_RDWR|os.O_APPEND|os.O_CREAT|os.O_TRUNC

    def trace(event,args):
        if event != "open" or not isinstance(args[0],(str,bytes)):
            return
        p = Path(os.fsdecode(args[0])).resolve()
        if args[2] & write:
            if recheck or p != CACHE:
                raise PermissionError(p)
        elif p.is_relative_to(ROOT) and not p.is_relative_to(AUDIT) and p.is_file() and p.suffix != ".pyc":
            files.add(p)

    sys.addaudithook(trace)
    import B9_contact_span as source
    import numpy as np
    import flint
    assert flint.__version__ == "0.9.0" and np.__version__ == "2.3.5"
    recipes = read(B/"B9-contact-span.json")
    for name,h in recipes["source_hashes"].items():
        assert digest(B/name) == h, name
    hall, spin_weights, scalar_products, n, normal, weights, info = source.setup()
    assert n == 262 and hall.shape == (len(info),15,2,4,4*n)
    six = tuple(range(6))
    pairs = list(combinations(six,2))
    masses = list(combinations_with_replacement(range(6),2))

    def independent_columns(alpha):
        # Contract each of the four Q, F, psi, psi momentum choices separately.
        projected = np.zeros(hall.shape[:3]+(4*n,), dtype=np.int64)
        for a,coefficient in enumerate(alpha):
            projected += coefficient*hall[:,:,:,a,:].astype(np.int64)
        projected %= P
        gram = (-normal*(projected[:,:,0,:]*projected[:,:,1,:] % P)) % P

        def haf(labels):
            if len(labels) == 2:
                return gram[:,pairs.index(tuple(labels)),:]
            first, rest = labels[0], labels[1:]
            total = np.zeros((len(info),4*n),dtype=np.int64)
            for j,other in enumerate(rest):
                sub = rest[:j]+rest[j+1:]
                total += (gram[:,pairs.index((first,other)),:]*haf(sub)) % P
            return total % P

        all_orientations = (haf(six)*spin_weights % P).reshape(len(info),n,4)
        return ((all_orientations.sum(axis=2).T % P) @ scalar_products) % P

    values, prev, row_block = [], None, None
    for alpha, mass in recipes["independent_recipes"]:
        if alpha != prev:
            row_block = independent_columns(alpha)
            prev = alpha
        values.append(row_block[:,masses.index(tuple(mass))].tolist())
    matrix = list(map(list,zip(*values,strict=True)))
    assert len(matrix) == n and all(len(row)==n for row in matrix)
    for module in list(sys.modules.values()):
        if getattr(module,"__file__",None):
            p = Path(module.__file__).resolve()
            if p.is_relative_to(ROOT) and not p.is_relative_to(AUDIT) and p.suffix == ".py":
                files.add(p)
    inputs = {p.relative_to(ROOT).as_posix():digest(p) for p in sorted(files)}
    packet = {"matrix_mod_65537":matrix, "input_sha256":inputs}
    if recheck:
        assert packet == json.loads(gzip.decompress(CACHE.read_bytes()))
    else:
        output = json.dumps(packet,sort_keys=True,separators=(",",":")).encode()
        CACHE.write_bytes(gzip.compress(output,compresslevel=6,mtime=0))
    print("Reconstructed all 262 columns from the certified recipes.",flush=True)


def run():
    packet = json.loads(gzip.decompress(CACHE.read_bytes()))
    for name,h in packet["input_sha256"].items():
        assert digest(ROOT/name) == h, name
    matrix = packet["matrix_mod_65537"]
    ref = read(B/"B9-weighted-contact.json")
    fixed = read(B/"B9-weighted-fixed.json")
    recipes = read(B/"B9-contact-span.json")
    # The archived per-fixture numbers precede the 1/8 charged-axis average.
    column = [Q(x)/8 for x in ref["per_fixture"]]
    scalar = sum(column)
    assert str(scalar) == ref["weight_sum"] == fixed["independent_tensor_sum"]
    assert [mod(scalar,p) for p in (1009,P)] == [267,54029]
    assert recipes["independent_recipes"][0] == [[1,0,0,0],[0,0]]
    with ZipFile(D2) as z:
        weights = list(map(int,json.loads(z.read("d2-source-only-dual.json"))["raw_integer_covector"]))
    with ZipFile(D9) as z:
        target = list(map(mod,json.loads(z.read("d9-mixed-result.json"))["physical_rows"]))
    assert len(weights) == len(target) == len(column) == len(matrix) == 262
    assert all(len(row)==262 for row in matrix)
    assert all(w*row[0]%P==mod(x) for w,row,x in zip(weights,matrix,column,strict=True))
    # A fresh row elimination. The project rank search adds columns one at a time.
    order = recipes["independent_rows"]
    assert sorted(order) == list(range(262))
    aug = [matrix[i][:]+[target[i]] for i in order]
    n = len(aug)
    det = 1
    for j in range(n):
        i = next(i for i in range(j,n) if aug[i][j])
        if i != j:
            aug[i],aug[j] = aug[j],aug[i]
            det = -det
        pivot = aug[j][j]
        det = det*pivot%P
        ip = pow(pivot,-1,P)
        part = [x*ip%P for x in aug[j][j+1:]]
        aug[j][j:] = [1]+part
        for i in range(j+1,n):
            f = aug[i][j]
            if f:
                aug[i][j:] = [0]+[(x-f*y)%P for x,y in zip(aug[i][j+1:],part,strict=True)]
    assert det == recipes["determinant"] == 13632
    sol = [0]*n
    for i in reversed(range(n)):
        sol[i] = (aug[i][-1]-sum(x*y for x,y in zip(aug[i][i+1:n],sol[i+1:],strict=True)))%P
    assert all(sum(x*y for x,y in zip(row,sol,strict=True))%P==t for row,t in zip(matrix,target,strict=True))
    # The independent first-normal test uses different spectra. The two upstream
    # computations supply separate lists of eight charged-slot contractions.
    mixed = {t["seed"]:t for t in read(B/"B9-trace-mixed.json")["tables"]}
    trace_count = 0
    for table in read(B/"B9-trace-all.json")["tables"]:
        raw = mixed[table["seed"]]
        for record in table["data"]:
            k = record["label"]
            expected = Q(raw["alternate_first_pivot"] if record["pivot_choice"] else raw["raw_trace"][k])
            assert sum(map(Q,record["individual_cubic"])) == Q(record["adjustment"]) == expected
            if not record["pivot_choice"]:
                assert sum(map(Q,raw["terms"][k])) == expected
            trace_count += 1
    assert trace_count == 14
    return {"rows":n,"rational_rank_from_good_prime":n,"det_mod_65537":det,
            "different_spectra_first_normal_trace_equalities_Q":trace_count,
            "weighted_reference_mod_1009_65537":[267,54029],"weighted_summands_checked":n,
            "released_mixed_equations_checked_mod_65537":n,"nonzero_modular_solution_entries":sum(bool(x) for x in sol)}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--generate",action="store_true")
    mode.add_argument("--recheck",action="store_true")
    p.add_argument("--flint-dir",type=Path)
    args=p.parse_args()
    if args.generate or args.recheck:
        build(args.flint_dir,args.recheck)
    else:
        print(json.dumps(run(),indent=2))
