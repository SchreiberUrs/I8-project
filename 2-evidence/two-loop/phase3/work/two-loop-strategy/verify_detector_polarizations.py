"""Flatten the released ten-wave tester on its eight neutral polarization slots."""
from itertools import combinations
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def load_public():
    public = Path(__file__).resolve().parents[3] / "I8"
    cert = public / "2-evidence/provenance/collab/certificates"
    with ZipFile(cert/"order3-centered-separation/order3-centered-separation.zip") as z:
        data = json.loads(z.read("compact-fixed-reference-tests.json"))
    with ZipFile(cert/"order3-diagnostics/D2-audit.zip") as z:
        dual = json.loads(z.read("d2-source-only-dual.json"))
    assert data["labels"] == dual["spectrum"]
    return data["fixtures"], list(map(int,dual["raw_integer_covector"]))


def screens(fixture):
    species,momenta,polarizations = fixture
    assert species == [1]*8
    result = []
    for p,v in zip(momenta,polarizations,strict=True):
        j = next(i for i,x in enumerate(p) if x)
        assert p[j] == 1
        result.append([v[i]-v[j]*p[i] for i in range(4) if i != j])
    return result


def rank(matrix,modulus):
    a = np.asarray(matrix,dtype=np.int64).copy() % modulus
    i = 0
    for j in range(a.shape[1]):
        pivots = np.flatnonzero(a[i:,j])
        if pivots.size == 0:
            continue
        k = i + int(pivots[0])
        a[[i,k],:] = a[[k,i],:]
        a[i,j:] = a[i,j:] * pow(int(a[i,j]),-1,modulus) % modulus
        a[i+1:,j:] = (a[i+1:,j:] - a[i+1:,j,None]*a[i,None,j:]) % modulus
        i += 1
        if i == len(a):
            break
    return i


def unfold(tensor,axes):
    axes = tuple(axes)
    others = tuple(i for i in range(8) if i not in axes)
    return np.transpose(tensor,axes+others).reshape(3**len(axes),-1)


def census(records,weights,p):
    tensor = np.zeros((3,)*8,dtype=np.int64)
    assert len({str(f[1]) for f in records}) == 1
    for f,w in zip(records,weights,strict=True):
        if not w:
            continue
        v = np.array([1],dtype=np.int64)
        for x in screens(f):
            v = np.kron(v,x)
        tensor += (w % p)*v.reshape((3,)*8)
    tensor %= p
    sym = ((tensor + tensor.swapaxes(0,1) + tensor.swapaxes(2,3)
            + tensor.swapaxes(0,1).swapaxes(2,3))*pow(4,-1,p)) % p
    natural = tuple(rank(unfold(tensor,range(k)),p) for k in range(1,8))
    symmetric = tuple(rank(unfold(sym,range(k)),p) for k in range(1,8))
    split_ranks = {}
    for axes in combinations(range(8),4):
        if axes[0] != 0:
            continue
        r = rank(unfold(tensor,axes),p)
        sr = rank(unfold(sym,axes),p)
        split_ranks[r,sr] = split_ranks.get((r,sr),0)+1
    return natural,symmetric,split_ranks


if __name__ == "__main__":
    fixtures,weights = load_public()
    assert len(fixtures) == 262 and sum(bool(w) for w in weights) == 231
    full_momentum=[sum(v[i] for v in fixtures[0][1]) for i in range(4)]
    # Fixed-input charged frames in the original order and in reversed frequency.
    # The form tester is a horizontal vector modulo its charged momentum.
    # The odd tester is a covector in the annihilator of that momentum.
    plus=np.array([0,0,0,0,1])
    minus=-np.array(full_momentum+[1])
    axes=np.eye(5,dtype=np.int64)[:4]
    reversed_odd=axes.copy()
    reversed_odd[:,4]=-np.array(full_momentum)
    assert np.all(axes@plus==0) and np.all(reversed_odd@minus==0)
    assert rank(np.vstack((axes,plus)),65537)==5
    assert rank(np.vstack((axes,minus)),65537)==5
    charged=np.zeros((8,8),dtype=np.int64)
    charged[:4,4:]=np.eye(4,dtype=np.int64)
    charged[4:,:4]=-np.eye(4,dtype=np.int64)
    assert rank(charged,65537)==8
    for prime in (1009,65537):
        raw,sy,counts=census(fixtures,weights,prime)
        assert raw==(3,9,27,81,27,9,3) and sy==(3,6,18,36,27,9,3)
        if prime==65537:
            assert counts=={(81,36):1,(81,54):22,(81,81):12}
        print(prime,"successive raw split ranks",raw,"pair-symmetrized",sy)
        print("balanced bipartitions by (raw,symmetric) rank:",sorted(counts.items()))
    print("Charged trace rank 8; full ten-slot product-tester bounds 648 through 1848.")

