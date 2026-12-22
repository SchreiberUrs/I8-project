"""Replay driver for the paper-3 evidence snapshot (written by the packaging agent, 22 Nov 2026).
Run from the phase3/ folder:  python3 replay/run_replays.py [ID ...]   (python>=3.10, numpy, sympy, scipy, python-flint 0.9.0)
Each replay runs in its own folder with a per-replay time limit; results go to replay/out/<ID>.txt and replay/results.jsonl."""
import subprocess,sys,time,json,os,shlex
from pathlib import Path
P3=Path(__file__).resolve().parents[1]
PY=[os.environ.get('REPLAY_PYTHON',sys.executable),'-B','-X','utf8']
R=[ # id, folder, command, limit seconds, what the paper cites it for
 ('G1-counting','work/audit-paper3-g1','scripts/g11_counting.py',170,'counting, class equation (G1)'),
 ('G1-degree13','work/audit-paper3-g1','scripts/g14_degree13.py',170,'route G (G1)'),
 ('G1-g12_pole_polynomial','work/audit-paper3-g1','scripts/g12_pole_polynomial.py',170,'G1 component of replay_all.sh'),
 ('G1-g12_superspace_rank','work/audit-paper3-g1','scripts/g12_superspace_rank.py',170,'G1 component of replay_all.sh'),
 ('G1-g12_superspace_fit','work/audit-paper3-g1','scripts/g12_superspace_fit.py',170,'G1 component of replay_all.sh'),
 ('G1-g13_clifford','work/audit-paper3-g1','scripts/g13_clifford.py',170,'G1 component of replay_all.sh'),
 ('G1-g13_pentagon','work/audit-paper3-g1','scripts/g13_pentagon.py',170,'G1 component of replay_all.sh'),
 ('G1-g13_pentagon_angular','work/audit-paper3-g1','scripts/g13_pentagon_angular.py',170,'G1 component of replay_all.sh'),
 ('G1-g15_vacuum_residues','work/audit-paper3-g1','scripts/g15_vacuum_residues.py',170,'G1 component of replay_all.sh'),
 ('B2','loop/two-loop-B/work','replay_B2.py',170,'normalization 442368, mu=-2'),
 ('G3a-normalization','work/audit-paper3-g3a','scripts/g3a1_normalization_check.py',170,'normalization (G3a)'),
 ('S-audit-replay','work/audit-two-loop-strategy','audit_replay.py',175,'strategy audit: 21 checks, 244 input hashes'),
 ('S-extreme','work/audit-two-loop-strategy','audit_extreme.py',170,'ten-plane separation (P1-P3)'),
 ('S-evidence','work/audit-two-loop-strategy','audit_evidence.py',170,'ten-plane separation (P1-P3)'),
 ('A12-receipts','loop/two-loop-A/work','A0012_verify_receipts.py',170,'explicit relative functionals'),
 ('B9-verify','loop/two-loop-B/work','B9_verify.py --replay',170,'absolute nine-plane'),
 ('G4a-B9','work/audit-paper3-g4a','scripts/g4a_b9_checks.py ../.. results/b9_checks.json',170,'absolute nine-plane (G4a)'),
 ('S-plane-contact','work/audit-two-loop-strategy','audit_plane_contact.py',170,'absolute nine-plane'),
 ('S-plane-span','work/audit-two-loop-strategy','audit_plane_span.py',170,'absolute nine-plane'),
 ('S-periods','work/audit-two-loop-strategy','audit_periods.py',170,'route U, Schwinger, torus'),
 ('B4','loop/two-loop-B/work','../../../replay/replay_B4_portable.py',170,'4, 5, 6 fields (needs vendored modules and matrices)'),
 ('B5-replay','.','loop/two-loop-B/work/replay_B5.py',170,'seven-field bounds (B5; vendored modules)'),
 ('B5-sixplane-sizes','loop/two-loop-B/work','B5_sixplane_11_sizes.py',170,'B5 smoke test (vendored module)'),
 ('B5-overlap','loop/two-loop-B/work','B5_overlap_replay.py',170,'collinear (8,1) hook (B5; vendored modules)'),
 ('G2-assemble','work/audit-paper3-g2','scripts/g25_assemble.py',170,'seven-field reads (receipt level)'),
 ('G2-linear','work/audit-paper3-g2/scripts','g25_linear.py ../out/g25_assemble.json',170,'seven-field reads (receipt level)'),
 ('S-higher-fill','work/audit-two-loop-strategy','audit_higher_fill.py',170,'seven-field fills'),
 ('TLS-verify-strategy','work/two-loop-strategy','verify_strategy.py',170,'seven-field fills'),
 ('TLS-higher-row','work/two-loop-strategy','verify_higher_row.py',170,'seven-field fills'),
 ('A11-nine','loop/two-loop-A/work','A0011_nine.py',170,'nine reads (vendored modules)'),
 ('A11-ten','loop/two-loop-A/work','A0011_ten.py',170,'ten reads (vendored modules)'),
 ('A10-Q3330','loop/two-loop-A/work','A0010_Q3330.py',170,'3330 read reassembly (vendored modules)'),
 ('A8-merge','loop/two-loop-A/work','A0008_merge.py',170,'blind pilot (A0008_inputs)'),
 ('B11-verify','loop/two-loop-B/work','B11_verify.py',170,'seven-field fills'),
 ('G4a-B11','work/audit-paper3-g4a','scripts/g4a_b11_checks.py ../.. results/b11_checks.json',170,'seven-field fills (G4a)'),
 ('G4a-dilation','work/audit-paper3-g4a','scripts/g4a_dilation.py ../.. 18002 3 0 12 results/dilation_18002_x3_0_12.json',170,'seven-field fills (G4a)'),
 ('G3b-replay-all','work/audit-paper3-g3b','bash:replay_all.sh',170,'cost (G3b)'),
 ('A16','loop/two-loop-A/work','A0016_verify.py replay',170,'pure-spinor route'),
 ('A17','loop/two-loop-A/work','A0017_verify.py replay',170,'pure-spinor route'),
 ('G4b-pure-spinor','work/audit-paper3-g4b','scripts/pure_spinor.py',170,'pure-spinor route (G4b)'),
 ('G4b-cartan','work/audit-paper3-g4b','scripts/cartan_invariants.py',170,'pure-spinor route (G4b)'),
 ('G4b-spinor-geometry','work/audit-paper3-g4b','scripts/spinor_geometry.py',170,'pure-spinor route (G4b)'),
 ('A18','loop/two-loop-A/work','A0018_verify.py replay',170,'Hamiltonian row'),
 ('G4b-misc','work/audit-paper3-g4b','scripts/misc_checks.py',170,'Hamiltonian row (G4b)'),
 ('B10','loop/two-loop-B/work','B10_verify.py --replay',170,'background field'),
 ('G4b-protected-span','work/audit-paper3-g4b','scripts/protected_span.py',170,'background field (G4b)'),
 ('B13','loop/two-loop-B/work','B13_replay.py',170,'charged-cycle failure'),
 ('B14','loop/two-loop-B/work','B14_replay.py',170,'one-circle test'),
 ('G4b-modular','work/audit-paper3-g4b','scripts/modular_check.py',170,'one-circle test (G4b)'),
 ('A19','loop/two-loop-A/work','A0019_verify.py',170,'detector support'),
 ('A20','loop/two-loop-A/work','A0020_verify.py',170,'detector support'),
 ('B15','loop/two-loop-B/work','B15_replay.py',170,'detector support'),
 ('B18','loop/two-loop-B/work','B18_replay.py',170,'detector support'),
 ('G4b-ledger','work/audit-paper3-g4b','scripts/ledger.py',170,'detector support (G4b)'),
 ('A21','loop/two-loop-A/work','A0021_verify.py',170,'cost per reading'),
 ('A22','loop/two-loop-A/work','A0022_verify.py check',170,'cost per reading'),
 ('B19','loop/two-loop-B/work','B19_replay.py',170,'cost per reading'),
 ('B21','loop/two-loop-B/work','B21_replay.py',170,'cost per reading'),
 ('Premises-replay-all','work/audit-premises','bash:replay_all.sh ../..',170,'plane-prescription premises'),
 ('B20','loop/two-loop-B/work','B20_replay.py',170,'plane-prescription premises'),
 ('U-evanescent','work/theorist-ultra','evanescent_cut_kernel.py',170,'on-shell shortcuts'),
 ('U-ward-single-cut','work/theorist-ultra','ward_single_cut.py',170,'on-shell shortcuts'),
 ('CK-audit-replays','work/audit-C-contour','replay/run_replays.py',170,'pure-spinor findings (C-contour audit)'),
 ('A-check-orders','work/strategy/agent-A/falsify','check_orders.py',170,'higher orders'),
 ('A-order-four','work/strategy/agent-A/falsify','order_four_controls.py',170,'higher orders'),
 ('A-followup-003','work/strategy/agent-A','check_followup_003_a5.py',170,'O1 coefficient'),
 ('A-rank-one','work/strategy/agent-A','check_rank_one.py',170,'one normal direction'),
 ('A-handoff-check','work/strategy/agent-A/cost','handoff_check.py',170,'overnight cost'),
 ('TLS-circle-flags','work/two-loop-strategy','verify_circle_flags.py',170,'torus, circle chain'),
 ('TLS-torus-mean','work/two-loop-strategy','verify_torus_mean.py',170,'torus, circle chain'),
 ('S-ramond','work/audit-two-loop-strategy','audit_ramond.py',170,'torus, circle chain'),
 ('S-kinematics','work/audit-two-loop-strategy','audit_kinematics.py',170,'torus, circle chain'),
 ('Six-replay','work/six-particle-check','replay.py',170,'six-particle check'),
 ('Six-followup','work/six-particle-check','replay_followup.py',170,'six-particle check'),
 ('G3a-six-independent','work/audit-paper3-g3a','scripts/g3a3_independent_check.py',170,'six-particle check (G3a)'),
]+[('E%d'%i,'loop/two-loop-E/work','E%04d_replay.py'%i,170,'pure-spinor findings (track E)') for i in range(1,8)]\
 +[('Fable-'+d,'work/fable/'+d,'bash:run_all.sh',170,'lower-dimensional calibrations') for d in ('5d-sugra','5d-stage2','5d-stage3')]\
 +[('Fable-toy','work/fable/toy-model/scripts','bash:run_all.sh',170,'lower-dimensional calibrations')]
OUT=P3/'replay'/'out'; OUT.mkdir(exist_ok=True); RES=P3/'replay'/'results.jsonl'
done={json.loads(l)['id'] for l in open(RES)} if RES.exists() else set()
sel=set(sys.argv[1:]); budget=float(os.environ.get('BUDGET','1e9')); t00=time.time()
for rid,folder,cmd,lim,why in R:
    if sel and rid not in sel: continue
    if not sel and rid in done: continue
    if time.time()-t00>budget: break
    cwd=P3/folder
    if cmd.startswith('bash:'): argv=['bash']+shlex.split(cmd[5:])
    else: argv=PY+shlex.split(cmd)
    t0=time.time()
    try:
        p=subprocess.run(argv,cwd=cwd,capture_output=True,timeout=lim,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'))
        rc=p.returncode; out=p.stdout.decode('utf8','replace'); err=p.stderr.decode('utf8','replace')
    except subprocess.TimeoutExpired as e:
        rc='timeout'; out=(e.stdout or b'').decode('utf8','replace'); err=(e.stderr or b'').decode('utf8','replace')
    dt=round(time.time()-t0,1)
    (OUT/f'{rid}.txt').write_text(f'$ cd {folder} && {" ".join(argv[0:1]+argv[1:])}\n# exit {rc}, {dt} s\n--- stdout ---\n{out}\n--- stderr ---\n{err}\n')
    rec=dict(id=rid,folder=folder,cmd=cmd,rc=rc,seconds=dt,cited_for=why,tail=(out.strip().splitlines() or [''])[-1][:300],err_tail=(err.strip().splitlines() or [''])[-1][:300])
    open(RES,'a').write(json.dumps(rec)+'\n'); print(rid,rc,dt,rec['tail'][:150],'|',rec['err_tail'][:150],flush=True)
