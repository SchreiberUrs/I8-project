"""Exact Gate A checks. No loop calculation or claim of BV-to-residue descent.

Python >=3.11; standard library for this script and public core replay.
Use --public-mode physical or kernel only with NumPy/python-flint available.
Every extracted file is inside a checked disposable scratch directory.
"""
import argparse
from contextlib import ExitStack
from datetime import datetime, timezone
from fractions import Fraction as Q
import gzip
import hashlib
import io
import json
from math import gcd
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
DEFAULT_RELEASE = Path(r'I8/2-evidence\order-three-code')
EXPECTED = 'c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def dot(a, b):
    return sum(x*y for x,y in zip(a,b, strict=True))


def json_member(z, name):
    raw = z.read(name)
    return json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)


def exact_checks(release):
    with ExitStack() as stack:
        z = stack.enter_context(ZipFile(release / 'certificates.zip'))
        names = {
            'd2': 'certificates/order3-diagnostics/D2-audit.zip',
            'sep': 'certificates/order3-centered-separation/order3-centered-separation.zip',
            'd9': 'certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip',
        }
        packet_bytes = {k:z.read(v) for k,v in names.items()}
        packets = {k:stack.enter_context(ZipFile(io.BytesIO(v))) for k,v in packet_bytes.items()}
        dual = json_member(packets['d2'], 'd2-source-only-dual.json')
        local = json_member(packets['sep'], 'local-data.json.gz')
        fixed = json_member(packets['d9'], 'd9-fixed-inputs.json.gz')
        a = list(map(int, dual['raw_integer_covector']))
        assert a == list(map(int, fixed['raw_integer_covector']))
        assert len(a) == 262
        G = local['binary']
        assert G == fixed['binary_matrix']
        assert len(G) == 262 and all(len(row)==787 for row in G)
        x = list(map(Q, local['particular']))
        reconstructed = [dot(row,x) for row in G]
        physical = [Q(v,fixed['mixed_denominator']) for v in fixed['mixed_numerators']]
        assert reconstructed == physical
        val = dot(a,physical)
        assert val.denominator == 1 and str(val) == str(dual['value'])
        assert val < 0 and int(val)%1009 == 950
        assert digest(str(val).encode('ascii')) == EXPECTED
        rel = fixed['relative_columns_numerator']
        assert len(rel)==262 and all(len(row)==419 for row in rel)
        assert all(dot(a,col)==0 for col in zip(*rel))
        eta = {int(i):int(c) for i,c in fixed['primitive_row_weights']}
        b = [eta.get(i,0) for i in fixed['primitive_labels']]
        liftcols = list(zip(*fixed['primitive_upper_columns']))
        assert len(liftcols)==11
        assert all(dot(b,list(map(Q,col)))==0 for col in liftcols)
        ag = [dot(a,col) for col in zip(*G)]
        bad = ag[31]-ag[32]+ag[33]
        assert bad%1009 == 654
        assert sum(bool(v) for v in ag)==779
        # This exact membership is a numerical-domain statement only.
        # It does not show that x is the residue of any admissible BV counterterm.
        assert all(y-p==0 for y,p in zip(reconstructed,physical))
        census = json_member(packets['d9'], 'd9-ordinary-cut-coverage.json')
        geom = census['geometries'][0]
        h = [[a+b for a,b in zip(u,v)] for u,v in zip(geom['center'],geom['hard_velocity'])]
        aa,bb = geom['at_one_dual_a'],geom['at_one_dual_b']
        assert all(sum(v[k] for v in h)==0 for k in range(5))
        assert all(sum(v[k] for v in aa)==sum(v[k] for v in bb)==0 for k in range(5))
        assert all(dot(v,u)==dot(v,w)==0 for v,u,w in zip(h,aa,bb))
        slopes=[]
        for cut in census['cuts']:
            H=[sum(h[i][k] for i in cut) for k in range(5)]
            slopes.append([2*dot(H,[sum(v[i][k] for i in cut) for k in range(5)]) for v in (aa,bb)])
        assert slopes==geom['slopes'] and all(y for x,y in slopes)
        assert len(set(Q(x,y) for x,y in slopes))==501
        counts={}
        for index,order,label in census['order_assignment']:
            k=1+len(census['cuts'][index]); ell=12-k
            degrees=(2+6*order,2+6*(3-order)); ceilings=(3*k-7,3*ell-7)
            if sum(c-c%2 for c in ceilings)<22:
                got='even-side ceiling'
            elif any(d<c for d,c in zip(degrees,ceilings)):
                got='negative odd-side polynomial degree'
            else:
                got='classical times nine' if k==3 else 'five times seven'
            assert got==label
            counts[got]=counts.get(got,0)+1
        assert counts==census['counts'] and sum(counts.values())==2004
        A=Q(1,384); C=Q(1,491520)
        assert C/A**2==Q(3,10)
        assert A**3==Q(1,56623104)
        # pi powers and hbar/kappa/length factors remain symbolic.
        lp_a=4*A  # coefficient of pi^2 l_p^6
        lp_c=16*C # coefficient of pi^4 l_p^12
        assert lp_a==Q(1,96) and lp_c==Q(1,30720)
        assert lp_a**3==Q(1,884736)
        kappa_cube=Q(4,2**10)*A**3 # coefficient of hbar^2 kappa^4/pi^10
        assert kappa_cube==Q(1,14495514624)
        # D3's exact nonunit-frame example, with no physical calibration implied.
        t,lam,sigma,g0,xi=Q(7,3),Q(-5,2),Q(2,7),Q(-11,5),Q(13,17)
        assert Q(3,10)*lam**2/t==Q(45,56)
        assert sigma*lam==Q(-5,7)
        assert xi*(sigma*lam)**3/g0==Q(8125,64141)
        mu=xi*(sigma*t)**3/g0
        assert mu*(lam/t)**3==Q(8125,64141)
        # Minimal exact complex: d(b)=p+w, O=p, a=(1,0).
        # O is nonexact, yet a does not kill d(b); a'=(1,-1) does.
        boundary=(1,1); obstruction=(1,0)
        assert dot((1,0),boundary)==1 and dot((1,-1),boundary)==0
        assert dot((1,-1),obstruction)==1
        assert obstruction[0]*boundary[1]-obstruction[1]*boundary[0]!=0
        return {
            'scope': 'Exact classical calibration and domain diagnostics only; G2 descent and G4 absolute scale are not proved.',
            'input_packets_sha256': {names[k]:digest(v) for k,v in packet_bytes.items()},
            'source_integer': str(val), 'source_digits_without_sign':len(str(abs(val))),
            'source_decimal_sha256':EXPECTED, 'source_mod1009':950,
            'covector_length':len(a), 'covector_support':sum(bool(v) for v in a),
            'exact_relative_zeros':419, 'exact_lift_zeros':11,
            'unrestricted_pullback_support':sum(bool(v) for v in ag),
            'three_graph_integer':str(bad), 'three_graph_mod1009':bad%1009,
            'three_graph_decimal_sha256':digest(str(bad).encode('ascii')),
            'unrestricted_source_membership_exact':True,
            'unrestricted_source_witness': 'local-data.json.gz: particular; G x = P on all 262 rows, not a physical BV lift',
            'separated_roots':501, 'order_assignments':2004, 'cut_counts':counts,
            'cpy_ratio':str(C/A**2), 'cpy_cube':str(A**3),
            'lp_cube_pi6_coefficient':str(lp_a**3),
            'hbar2_kappa4_over_pi10_coefficient':str(kappa_cube),
            'D3_nonunit_source_multiplier':'8125/64141',
            'unknown_absolute_multiplier':'mu = xi*(sigma*t0)^3/g0',
            'boundary_toy_model':{'boundary':[1,1], 'obstruction':[1,0], 'audited_component':[1,0], 'corrected_dual':[1,-1]},
        }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release',type=Path,default=DEFAULT_RELEASE)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--public-mode',choices=('core','physical','kernel'))
    parser.add_argument('--scratch',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    result=exact_checks(args.release.resolve())
    if args.public_mode:
        if not args.scratch or not args.scratch.is_dir():
            raise SystemExit('--public-mode requires an existing --scratch outside the public release.')
        scratch=args.scratch.resolve(); release=args.release.resolve()
        if scratch.is_relative_to(release) or scratch==release:
            raise SystemExit('Refusing scratch inside the public release.')
        proc=subprocess.run([sys.executable,'-X','utf8','-B',str(release/'replay.py'),args.public_mode,'--scratch',str(scratch)],capture_output=True,text=True,encoding='utf-8')
        result['public_replay']={'mode':args.public_mode,'exit_code':proc.returncode,'stdout':proc.stdout,'stderr':proc.stderr}
        if proc.returncode:
            print(proc.stdout); print(proc.stderr,file=sys.stderr)
            raise SystemExit(proc.returncode)
    if args.output:
        out=args.output.resolve()
        if not out.is_relative_to(HERE):
            raise SystemExit('Receipts must be written under the gateA directory.')
        out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('PASS: 430 exact upper zeros; signed source 950 mod 1009; three-graph 654; 501 separated roots.')
    print('PASS: exact source membership in unrestricted 787-coordinate numerical image (no physical lift claimed).')
    print('PASS: physical coefficient cubes and D3 scaling; unknown multiplier remains mu.')
    if args.public_mode:
        print('Public',args.public_mode,'replay passed.')


if __name__=='__main__':
    main()
