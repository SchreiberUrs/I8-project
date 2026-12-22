"""G3b audit: verify that every proposed Old string in the audit report occurs verbatim exactly once in the
paper-3 snapshot and in the live source, and that Old/New blocks have balanced braces and only use defined macros.
Usage: python3 -B g3b_oldnew_check.py <AUDIT.md> <snapshot-dir> <live-dir> <out.json>
"""
import sys, re, json, hashlib
from pathlib import Path
rep, snap, live, outp = Path(sys.argv[1]).read_text(encoding='utf-8'), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
def parse(text):
    lines = text.split('\n'); out = []; i = 0; cur = None
    while i < len(lines):
        m = re.match(r'\*\*(C\d+[a-z]?)\*\* file: ([\w.-]+)', lines[i])
        if m: cur = (m.group(1), m.group(2))
        if cur and lines[i] == 'Old:' and i + 1 < len(lines) and lines[i+1] == '```latex':
            j = i + 2; ob = []
            while lines[j] != '```': ob.append(lines[j]); j += 1
            k = j + 1
            while lines[k] != 'New:': k += 1
            assert lines[k+1] == '```latex'; k += 2; nb = []
            while lines[k] != '```': nb.append(lines[k]); k += 1
            out.append((cur[0], cur[1], '\n'.join(ob), '\n'.join(nb))); cur = None; i = k
        i += 1
    return out
blocks = parse(rep)
known = set(re.findall(r'\\newcommand\{\\(\w+)\}', (snap/'main.tex').read_text(encoding='utf-8')))
def balanced(s):
    d = 0
    for i, ch in enumerate(s):
        if ch == '{' and (i == 0 or s[i-1] != '\\'): d += 1
        if ch == '}' and (i == 0 or s[i-1] != '\\'): d -= 1
        if d < 0: return False
    return d == 0
res = []; allok = True
for cid, fname, old, new in blocks:
    st = (snap/fname).read_text(encoding='utf-8'); lt = (live/fname).read_text(encoding='utf-8')
    used = set(re.findall(r'\\(st[A-Za-z]+)', new))
    r = dict(id=cid, file=fname, snapshot_count=st.count(old), live_count=lt.count(old),
             old_balanced=balanced(old), new_balanced=balanced(new), status_macros_defined=all(m in known for m in used),
             live_sha256=hashlib.sha256((live/fname).read_bytes()).hexdigest(),
             snapshot_sha256=hashlib.sha256((snap/fname).read_bytes()).hexdigest())
    r['ok'] = r['snapshot_count'] == 1 and r['live_count'] == 1 and r['old_balanced'] and r['new_balanced'] and r['status_macros_defined']
    allok &= r['ok']; res.append(r)
json.dump(dict(n_blocks=len(res), all_ok=allok, blocks=res), open(outp, 'w'), indent=1)
for r in res: print(r['id'], r['file'], r['snapshot_count'], r['live_count'], r['old_balanced'], r['new_balanced'], r['status_macros_defined'], r['ok'])
print('blocks', len(res), 'ALL OK' if allok else 'FAIL')
