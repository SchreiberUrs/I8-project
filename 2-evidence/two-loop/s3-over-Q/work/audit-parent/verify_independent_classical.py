"""Independent normalizations, rational witnesses, and fixture/row comparisons for FOLLOWUP-002."""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt
from pathlib import Path
import importlib.util
import json
import hashlib
import os
import struct
import sys
import zipfile

import numpy as np
from classical_five import raw

area = Path(__file__).resolve().parent
work = area.parent
sealed = area / 'classical-sealed-inputs'
archive = work / 'two-loop/chi9-seven/work/ward-655f635d69f44225b95832ae23ad9794/certificates/20261116T141606Z-seven-current.zip'
assert os.getpriority(os.PRIO_PROCESS, 0) == 19 and len(os.sched_getaffinity(0)) == 1
assert not (area / 'inbox/STOP').exists()

def read(path):
    return json.loads(path.read_bytes())

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def quintic():
    # Cached pure four-creator chart, independent of the determinant/opening implementation under test.
    path = sealed / 'quintic_release.py'
    spec = importlib.util.spec_from_file_location('release_chart', path)
    chart = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(chart)
    sys.modules['classical_reference_chart'] = chart
    chart.states = lru_cache(None)(chart.states)
    chart.adapted = lru_cache(None)(chart.adapted)

    E = np.eye(5, dtype=object)
    M = np.array([[1,1,0,0,1],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,-2]], dtype=object)
    V = np.array([[2,-2,0,0,1],[0,2,0,0,0],[0,0,2,0,0],[0,0,0,2,0],[0,0,0,0,-1]], dtype=object).T
    assert np.array_equal(V @ M.T, 2*E) and chart.det(M.tolist()) == -2
    H = np.array([*E[:4], -sum(E[:4])], dtype=object)
    grid = np.array(list(product(range(4), repeat=5)))
    summary = {}
    for b,vec in [(1,{0,1,2,3}), (3,{3,4}), (5,set())]:
        form = sorted(set(range(5))-vec)
        vec = sorted(vec)
        bases = []
        for i,k in enumerate(H):
            pivot = next(j for j,z in enumerate(k) if z)
            js = [j for j in range(5) if j!=pivot]
            bases.append(np.stack([k[pivot]*E[j]-k[j]*E[pivot] if i in vec else E[j] for j in js]))
        canonical = None
        for transported in (False, True):
            h = H @ M if transported else H
            bs = [s @ (V if i in vec else M) for i,s in enumerate(bases)] if transported else bases
            for i in vec:
                assert not (bs[i] @ h[i]).any()
            pol = [s[grid[:,i]] for i,s in enumerate(bs)]
            vals = raw([h[i] for i in form], [pol[i] for i in form], [h[i] for i in vec], [pol[i] for i in vec])
            # Contract the release's four-creator recursion on all 4^4 exterior choices,
            # then test the output against all four allowed final polarizations.
            ht = tuple(tuple(row) for row in h)
            out = []
            for selected in product(range(4), repeat=4):
                external = [tuple(bs[i][k]) for i,k in enumerate(selected)]
                opened = chart.open_at((0,1,2,3),ht,external,set(vec))
                out.extend(chart.dot(opened,p) for p in bs[4])
            assert list(vals)==out and any(out), (b, transported)
            if transported:
                factor = (-2)**((b+1)//2)*2**len(vec)
                assert out == [factor*t for t in canonical]
            else:
                canonical = out
        summary[b] = dict(tested_per_frame=len(grid), frames=2,
                          nonzero_canonical=sum(t!=0 for t in canonical))
    return dict(sha256_chart=digest(path), sectors=summary)

def reverse_det(rows,p):
    assert p>1 and all(p%j for j in range(2,isqrt(p)+1))
    # Eliminate from the lower right on the transpose of the actual square minor.
    m = np.array([[x%p for x in row] for row in rows],dtype=np.int64).T.copy()
    n = len(m)
    assert m.shape == (n,n)
    d = 1
    for k in reversed(range(n)):
        piv = np.flatnonzero(m[:k+1,k])
        if not len(piv):
            return 0
        j = int(piv[-1])
        if j!=k:
            m[[j,k]] = m[[k,j]]
            d = -d
        pivot = int(m[k,k])
        d = (d*pivot)%p
        scale = m[:k,k:k+1]*pow(pivot,-1,p)%p
        m[:k,:k] = (m[:k,:k]-scale*m[k,:k])%p
    return d

def check_rooted_source(rhs):
    # Reuse only the archived input generator; compute the 35 sewings with the
    # separate release determinant implementation and explicit permutation parity.
    import ast
    from itertools import combinations
    from random import Random
    chart = sys.modules['classical_reference_chart']
    file = sealed/'archive-measure.py'
    definitions = [node for node in ast.parse(file.read_text()).body
                   if isinstance(node,ast.FunctionDef) and node.name=='waves']
    assert len(definitions)==1 and len(rhs)==97
    env = dict(Random=Random,scale=chart.scale,add=chart.add,dot=chart.dot)
    exec(compile(ast.Module(body=definitions,type_ignores=[]),str(file),'exec'),env)
    for r,expected in enumerate(rhs):
        h,x,a = env['waves'](8,1,3374+19*r,True)
        values = list(zip(h,x))
        total = 0
        for side in combinations(range(7),4):
            rest = [j for j in range(7) if j not in side]
            order = [*side,*rest]
            sign = (-1)**sum(k>l for i,k in enumerate(order) for l in order[i+1:])
            inner = chart.four_vector([values[j] for j in side])
            _, out = chart.four_vector([inner,*[values[j] for j in rest]])
            total += sign*chart.dot(out,a[0])
        assert total==expected, r
    return len(rhs)

def identify():
    co = read(area/'outbox/CLASSICAL-COCHAINS.json')
    assert digest(archive)==co['archive_sha256']
    with zipfile.ZipFile(archive) as z:
        def member(name):
            return json.loads(z.read('work/second-night/'+name))
        last = None
        out = {}
        for b,nr,nc in [(1,97,67),(3,615,585),(5,527,497),(7,60,31)]:
            q = co['seven'][str(b)]
            den = q['denominator']
            nums = q['numerator']
            assert len(nums)==nc and den>0
            if b==1:
                data = member('seven-binary-exact.json')
                upper,rhs = data['matrix'], data['rhs']
                rooted_count = check_rooted_source(rhs)
                prevden = 1
            else:
                upper = member(f'ward-upper-{b}-0-0-{nr}.json')
                lower = member(f'ward-lower-{b}-0-0-{nr}.json')
                prevnum,prevden = last
                assert len(lower)==nr and all(len(row)==len(prevnum) for row in lower)
                rhs = [sum(v*t for v,t in zip(row,prevnum)) for row in lower]
            assert len(rhs)==len(upper)==nr and all(len(row)==nc for row in upper) and any(rhs)
            assert all(sum(t*v for t,v in zip(nums,row))*prevden == den*y for row,y in zip(upper,rhs))
            idx = q['minor_rows']
            assert len(idx)==len(set(idx))==nc and min(idx)>=0 and max(idx)<nr
            sub = [upper[i] for i in idx]
            mods = [reverse_det(sub,p) for p in (1009,1013)]
            assert mods[0]==q['minor'] and all(mods)
            out[b] = dict(dimensions=[nr,nc],denominator=den,nonzero_rhs=sum(v!=0 for v in rhs),minor_mod_1009=mods[0],minor_mod_1013=mods[1])
            if b==1:
                out[b]['rooted_sources_recomputed'] = rooted_count
            last = nums,den
    return out

def dual_chart_row(row,expected):
    # Use the uncontracted four-term dual-basis sum on a full release row.
    from itertools import combinations
    from classical_rows import setup
    chart = sys.modules['classical_reference_chart']
    frames, _, evaluators = setup()
    unit = np.eye(5,dtype=np.int64)
    hs = [tuple(map(int,[*r[:4],0])) for r in frames[row]] + [(0,0,0,0,1)]
    hs.append(tuple(-sum(k) for k in zip(*hs)))
    base_p = [tuple(map(int,[*r[4:],0])) for r in frames[row]]
    totals = []
    pivots = set()
    for vec,form in ((8,9),(9,8)):
        forms = [*range(8),form]
        pieces = [Fraction(0),Fraction(0)]
        for axis in range(4):
            ext = [*base_p,tuple(unit[axis].tolist()),tuple(unit[axis].tolist())]
            if vec==9:
                ext[9] = tuple([*ext[9][:4],hs[9][axis]])
            for term,b in enumerate((5,7)):
                for side in combinations(forms,4 if b==5 else 6):
                    rest = [i for i in forms if i not in side]
                    # side is always the cochain receiving the internal form at q.
                    q = np.array([-sum(v) for v in zip(*(hs[i] for i in side))],dtype=np.int64)
                    pivot = int(np.argmax(np.abs(q)))
                    qp = int(q[pivot])
                    assert qp
                    pivots.add(qp)
                    ids = list(side) if b==5 else [*rest,vec]
                    op = chart.open_at(ids,hs,ext,{vec},first=(b==7))
                    wsum = 0
                    for j in range(5):
                        if j==pivot:
                            continue
                        xj = qp*unit[j]-int(q[j])*unit[pivot]
                        if b==5:
                            weight = op[j]
                            if weight:
                                # Seven-leg slot order is internal vector, external vector, then forms.
                                other = evaluators[b].one([-q,hs[vec],*[hs[i] for i in rest]],
                                    [xj,ext[vec]], [ext[i] for i in rest])
                        else:
                            weight = sum(int(v)*z for v,z in zip(xj,op))
                            if weight:
                                other = evaluators[b].one([*[hs[i] for i in side],q],[],
                                    [*[ext[i] for i in side],unit[j]])
                        if weight:
                            wsum += weight*other
                    pieces[term] += Fraction(wsum,qp*evaluators[b].den)
        totals.append(pieces)
    assert totals==expected and any(abs(x)>1 for x in pivots)
    return dict(row=row,parts=[[str(t) for t in pair] for pair in totals],pivots=sorted(pivots))

def release():
    framesfile = work/'strategy/agent-B/stages/package-v1.1/released_tests.npy'
    legacy = work/'audit-twisted/replay/d9/d9-ordinary-cubic-frames.bin'
    frames = np.load(framesfile,allow_pickle=False)
    buf = legacy.read_bytes()
    n, = struct.unpack_from('<i',buf)
    assert frames.shape==(n,8,8) and n==262 and len(buf)==4+n*(256+336)
    for i, row in enumerate(frames):
        assert np.array_equal(row, np.frombuffer(buf,'<i4',count=64,offset=4+i*592).reshape(8,8))
    pfile = work/'audit-twisted/replay/d9/d9-mixed-result.json'
    ref = list(map(Fraction,read(pfile)['physical_rows']))
    orig = read(sealed/'outbox/CLASSICAL-ROWS.json')
    ours = read(area/'outbox/CLASSICAL-ROWS.json')
    assert orig['rows']==ours['rows'] and len(ours['rows'])==len(ref)==n
    for i,(row,y) in enumerate(zip(ours['rows'],ref)):
        assert row['row']==i
        totals = list(map(Fraction,row['orientations']))
        parts = [[Fraction(z) for z in pair] for pair in row['parts']]
        assert parts==[[-2*y,-2*y],[2*y,2*y]] and totals==list(map(sum,parts))==[-4*y,4*y]
        assert (totals[1]-totals[0])/8==y
    assert ours['seven_calls']==orig['seven_calls'] and ours['bigint_fallbacks']==orig['bigint_fallbacks']
    for path in [pfile,framesfile,work/'strategy/agent-B/stages/pi1/third-order-source-262.json']:
        assert digest(path)==orig['inputs'][str(path.relative_to(work))]==ours['inputs'][str(path.relative_to(work))]
    assert digest(area/'outbox/CLASSICAL-COCHAINS.json')==orig['inputs']['char0/outbox/CLASSICAL-COCHAINS.json']
    dual = dual_chart_row(0,[[-2*ref[0]]*2,[2*ref[0]]*2])
    return dict(dual_chart=dual,rows=n,exact_component_comparisons=4*n,exact_orientation_comparisons=2*n,
                binary_frames_sha256=digest(legacy),row_payload_equal=True,nonzero_P=sum(t!=0 for t in ref),
                process_cpu_seconds=ours['cpu_seconds'],calls=ours['seven_calls'],fallbacks=ours['bigint_fallbacks'])

if __name__=='__main__':
    results = dict(quintic=quintic(),rational_lift=identify(),release=release())
    (area/'independent-char0-classical.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))
