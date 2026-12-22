"""Replay the intrinsic joint-space upper bound and its saturation by 430 global tensors."""
import hashlib
import io
import json
import gzip
import sys
from pathlib import Path

import numpy as np
from flint import fmpz_mat as Z, nmod_mat
from anatomy import CERT, D, HERE, payload, read

D4 = D/"D4-audit.zip"
D2 = D/"D2-audit.zip"
NINE = CERT/"nine-leg-reference"
AUDIT = CERT.parent/"order2"/"replays"/"order3-separation-independent.zip"

def frozen_functions(name):
    # Define only the archived functions; neither producer's main writes into the audit area.
    data = payload(D4,name)
    module = {"__name__":"h6_archived_"+name[:-3],"__file__":str(HERE/name)}
    exec(compile(data,name,"exec"),module)
    return module, hashlib.sha256(data).hexdigest()

def line_dimensions():
    ch, digest = frozen_functions("d4_cycles.py")
    data = read(D4,"d4-characters.json")
    for prime, expected in data["residues"]:
        assert ch["run"](5,prime)+ch["run"](4,prime) == expected
    modulus = 1
    for prime, residue in data['residues']:
        modulus *= prime
        assert all(x % prime == y for actual,expected in zip(data['koszul'],residue)
                   for x,y in zip(actual,expected))
    assert modulus > 2*int(data['bound'])
    neg = [sum((-1)**j*v for j,v in enumerate(row)) for row in data["koszul"][:-1]]
    assert neg == read(AUDIT,"receipts/negative-character-receipt.json")["negative_row"]
    return neg,digest

def geometry():
    m, digest = frozen_functions("d4_full_matrix.py")
    terms,cross,archived_negative = m["geometry"]()
    raw_negative = sum((1 if (ell+p+1)%2==0 else -1)*dim for ell,j,t,k,hs,ds in terms
                       for p,dim in enumerate(ds) if ell+p<0)
    assert raw_negative==archived_negative
    independent = read(AUDIT,"receipts/shear-boundary-receipt.json")
    frozen = read(D4,"d4-geometry.json")
    assert json.loads(json.dumps(terms)) == frozen["terms"]
    triples = []
    for ell,j,k,hard,middle in cross:
        p = -ell
        d = 9-j-k+p
        incoming = sum(h*m["d_rank"](k,p-1,d-1,w) for w,h in hard.items())
        outgoing = sum(h*m["d_rank"](k,p,d,w) for w,h in hard.items())
        assert incoming+outgoing == middle
        sec = [s for s in independent['sectors'] if (s['k'],s['p'],s['d'])==(k,p,d)]
        assert sum(s['hard_multiplicity']*s['incoming'] for s in sec)==incoming
        assert sum(s['hard_multiplicity']*s['outgoing'] for s in sec)==outgoing
        triples.append([ell,j,middle,incoming,outgoing])
    assert triples == frozen['cross']
    # Include the term at ell=0, which the volume-only count did not need.
    edge = []
    for j in range(2,10):
        if (13+5*j)%2: continue
        t=(13+5*j)//2
        k=3*(3-j)//2
        if not 0<=k<=9-j+6: continue
        dim=sum(n*m["dimension"](j,k,0,w,9-j) for w,n in m["hard"](j,t).items())
        if dim: edge.append([j,t,k,dim])
    assert edge==[[3,14,0,2]]
    return triples,raw_negative,edge,digest

def saturation():
    basis=read(D4,"d4-inputs/true-global-contact-basis.json")
    a=np.load(io.BytesIO(payload(D4,"d4-inputs/true-global-contact-minor.npz")))["a"]
    assert a.shape==(419,419) and len(basis['columns'])==419
    minor=int(nmod_mat((a%31).tolist(),31).det())
    assert minor==basis['residue']==14
    # Every relative column is the difference of positive volumes with its plane scalar removed.
    s=read(D4,"d4-plane.json")
    rows=json.loads((NINE/"selected-system.json").read_bytes())
    raw=np.frombuffer(gzip.decompress((NINE/"selected-primitive-matrix.i64.gz").read_bytes()),dtype="<i8").reshape(rows["shape"])
    M=Z(raw.tolist())
    d2=read(D2,"d2-unit-lifts.json.gz")
    X=Z([[int(v) for v in row] for row in d2["nums"]])
    rhs=Z(1394,11)
    for j in range(11):rhs[1383+j,j]=int(d2['den'])
    assert M*X==rhs
    minor_affine=int(nmod_mat((raw%1009).tolist(),1009).det())
    assert minor_affine==rows['minor_mod1009']==985
    marked=json.loads((NINE/"affine-geometry-ranks.json").read_bytes())
    assert all(row[3]==row[4]+row[5] for row in marked['cross'])
    assert 74-sum(row[4] for row in marked['cross'])==marked['negative']==1
    defect_ceiling=marked['negative_line']-marked['negative']
    assert defect_ceiling==1383
    return dict(relative_minor_mod31=minor, marked_matrix_minor_mod1009=minor_affine,
                marked_defect_ceiling=defect_ceiling, unit_identities=[1394,11],
                relative_directions=419,independent_unit_directions=11)

def run():
    neg,cycle_sha=line_dimensions()
    cross,negative,edge,shear_sha=geometry()
    line=sum((-1)**i*x for i,x in enumerate(neg))
    zero=sum(x[2] for x in cross)+edge[0][-1]
    outgoing=sum(x[4] for x in cross)
    # Truncated Euler through total degree zero can only decrease under later differentials.
    upper=line-negative+zero-outgoing
    lower=saturation()
    assert upper==lower['relative_directions']+lower['independent_unit_directions']==430
    return dict(line_negative_dimensions=neg,line_signed_sum=line,geometric_negative_signed_sum=negative,
                positive_geometric_diagonal=cross,edge=edge,total_zero_raw=zero,
                outgoing_at_total_zero=outgoing,truncated_euler_upper=zero-negative-outgoing,
                global_joint_upper=upper,attainment=lower,source_hashes=[cycle_sha,shear_sha])

if __name__=="__main__":
    result=run()
    path=HERE/"global-bound.json"
    if "--write" in sys.argv: path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    else: assert json.loads(path.read_bytes())==result
    print("Global bound and lower certificate:",result['global_joint_upper'],flush=True)

