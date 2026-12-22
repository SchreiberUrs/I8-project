"""G3b audit: SHA-256 of every input consulted (INPUTS-sha256.txt) and of this audit's own files (OUTPUTS-sha256.txt).
Usage (from work/audit-paper3-g3b): python3 -B scripts/g3b_hashes.py .
"""
import sys, hashlib
from pathlib import Path
me = Path(sys.argv[1]).resolve(); ws = me.parents[1]; root = ws.parent
inputs = ['work/audit-paper3-g3b/BRIEF-audit-paper3-g3b.md'] + \
 [f'loop/two-loop-A/outbox/REPORT-A-00{n}.md' for n in (12, 13, 14, 15)] + \
 [f'loop/two-loop-A/outbox/NOTE-A-0012-{n}.md' for n in (20, 21, 22, 24, 25)] + \
 [f'loop/two-loop-A/outbox/NOTE-A-0013-{n}.md' for n in (2, 6, 10, 12, 14)] + ['loop/two-loop-A/outbox/NOTE-A-0015-1.md'] + \
 [f'loop/two-loop-A/work/{f}' for f in ('A0012-onepoint-upper.json', 'A0012_onepoint_upper.py', 'A0012_nine_plane.py', 'A0012-final-manifest.json',
   'A0013-block-price.json', 'A0013-transfer-sensitivity.json', 'A0013-final-manifest.json', 'A0013_verify.py', 'A0013-quartic-shape.json',
   'A0015-ward-line.json', 'A0015_ward_line.py', 'A0015_verify.py', 'A0015-manifest.json')] + \
 ['loop/two-loop-B/outbox/REPORT-B-0008.md', 'loop/two-loop-B/outbox/REPORT-B-0009.md'] + \
 [f'loop/two-loop-B/outbox/NOTE-B-0009-{n}.md' for n in (31, 34, 38, 39)] + \
 ['loop/two-loop-B/outbox/REPORT-B-0010.md', 'loop/two-loop-B/outbox/NOTE-B-0010-6.md', 'loop/two-loop-B/outbox/NOTE-B-0010-8.md'] + \
 [f'loop/two-loop-B/work/{f}' for f in ('B9-zero-recoil.json', 'B9-manifest.json', 'B8-manifest.json')] + \
 ['work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md', 'work/audit-paper3-g2/AUDIT-paper3-g2.md',
  'work/two-loop-strategy/TWO-LOOP-PROOFS.md', 'archive/README.md'] + \
 sorted(str(p.relative_to(ws)) for p in (ws/'work/paper3/src').glob('*.tex'))
lines = []
for rel in inputs:
    p = ws/rel; lines.append(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  I8-workspace/{rel}')
z = root/'I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip'
lines.append(f'{hashlib.sha256(z.read_bytes()).hexdigest()}  I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip')
(me/'INPUTS-sha256.txt').write_text('\n'.join(lines) + '\n')
outs = []
for p in sorted(me.rglob('*')):
    if p.is_file() and p.name not in ('OUTPUTS-sha256.txt',) and 'patched-src' not in p.parts or (p.is_file() and 'patched-src' in p.parts and p.suffix in ('.tex', '.pdf')):
        if p.is_file() and p.name != 'OUTPUTS-sha256.txt':
            outs.append(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(me)}')
(me/'OUTPUTS-sha256.txt').write_text('\n'.join(outs) + '\n')
print(len(lines), 'inputs;', len(outs), 'outputs')
