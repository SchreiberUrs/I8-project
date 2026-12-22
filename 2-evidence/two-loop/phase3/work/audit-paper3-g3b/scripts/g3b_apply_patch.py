"""G3b audit: apply all proposed Old->New corrections and insertions I1/I2 to a COPY of the paper-3 snapshot
(in out/patched-src/) so that the proposed text can be compiled. Never touches work/paper3/.
Usage: python3 -B g3b_apply_patch.py <AUDIT.md> <snapshot-dir> <dest-dir>
"""
import sys, shutil, re, importlib.util
from pathlib import Path
rep = Path(sys.argv[1]).read_text(encoding='utf-8'); snap = Path(sys.argv[2]); dest = Path(sys.argv[3])
spec = importlib.util.spec_from_file_location('chk', str(Path(__file__).with_name('g3b_oldnew_check.py')))
src = Path(__file__).with_name('g3b_oldnew_check.py').read_text()
parse_src = src[src.index('def parse(text):'):src.index('blocks = parse(rep)')]
ns = {'re': re}; exec(parse_src, ns); parse = ns['parse']
dest.mkdir(parents=True, exist_ok=True)
for f in snap.iterdir():
    if f.suffix == '.tex': shutil.copyfile(f, dest/f.name)   # overwrite in place (no deletions needed)
for cid, fname, old, new in parse(rep):
    p = dest/fname; t = p.read_text(encoding='utf-8'); assert t.count(old) == 1, cid
    p.write_text(t.replace(old, new), encoding='utf-8')
def block_after(tag):
    i = rep.index(f'**{tag}**'); j = rep.index('```latex\n', i) + len('```latex\n'); k = rep.index('\n```', j)
    return rep[j:k]
i1, i2 = block_after('I1'), block_after('I2')
p = dest/'sec-intro.tex'; t = p.read_text(encoding='utf-8')
anchor = next(l for l in t.split('\n') if l.startswith('11 & Absolute nine-plane class'))
p.write_text(t.replace(anchor, anchor + '\n' + i1), encoding='utf-8')
p = dest/'app-audits.tex'; t = p.read_text(encoding='utf-8')
a2 = '\\subsection{The circle/IIA chain: normalizations and step status}'
assert t.count(a2) == 1
p.write_text(t.replace(a2, i2 + '\n\n' + a2), encoding='utf-8')
print('patched copy written to', dest)
