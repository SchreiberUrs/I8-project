"""Cache the exact rational weights for the two placement-prime comparisons."""
import hashlib,json,os
from fractions import Fraction
from pathlib import Path
import numpy as np
from independent import ROOT
from rational import evaluate_exact
os.environ["PLACEMENT_EXACT_LIB"]="packed_split.so" if (ROOT/"packed_split.so").exists() else "packed.so"
def residues(values,p):
    return np.asarray([[f.numerator*pow(f.denominator,-1,p)%p for f in row] for row in values],dtype=np.int64)
def read_weights(path):
    return [[Fraction(s) for s in row] for row in json.loads(path.read_text())["weights"]]
def placement_values(index,shape,place):
    name=ROOT/"receipts"/f"q-{index}.json"
    if name.exists():return read_weights(name)
    pilot=ROOT/"receipts"/f"packed-{index}.json"
    values=read_weights(pilot) if pilot.exists() else evaluate_exact(shape,place)
    temp=name.with_suffix(f".{os.getpid()}.tmp")
    temp.write_text(json.dumps(dict(index=index,weights=[[str(v) for v in row] for row in values]),separators=(",",":"))+"\n");temp.replace(name)
    return values
def weight_digest(vals):
    return hashlib.sha256(vals.astype("<i8").tobytes()).hexdigest()

