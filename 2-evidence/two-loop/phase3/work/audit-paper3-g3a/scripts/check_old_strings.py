#!/usr/bin/env python3
"""Check that every 'Old:' fenced block in AUDIT-paper3-g3a.md occurs verbatim (exactly once) in the
17:41Z snapshot: paper src files for C-items, CLAIMS-additions.yaml for Y-items, public CLAIMS.yaml for P-items."""
import re, glob, os, sys
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rep = open(os.path.join(HERE, 'AUDIT-paper3-g3a.md'), encoding='utf-8').read()
snap = os.path.join(HERE, 'inputs', 'paper3-snapshot-20261119T1741Z')
src = {os.path.basename(p): open(p, encoding='utf-8').read() for p in glob.glob(os.path.join(snap, 'src', '*.tex'))}
yaml_add = open(os.path.join(snap, 'root', 'CLAIMS-additions.yaml'), encoding='utf-8').read()
pub = open(os.path.join(HERE, 'inputs', 'public', 'CLAIMS.yaml'), encoding='utf-8').read()
items = re.findall(r'\*\*([CYP]\d+)\*\*[^\n]*\n(?:(?!\*\*[CYP]\d+\*\*).)*?Old:\n```\n(.*?)\n```', rep, re.S)
bad = 0
for tag, old in items:
    if tag[0] == 'C':
        hits = {f: t.count(old) for f, t in src.items() if old in t}
    elif tag[0] == 'Y':
        hits = {'CLAIMS-additions.yaml': yaml_add.count(old)} if old in yaml_add else {}
    else:
        hits = {'public CLAIMS.yaml': pub.count(old)} if old in pub else {}
    n = sum(hits.values())
    status = 'OK' if n == 1 else ('MISSING' if n == 0 else 'NOT UNIQUE')
    if n != 1: bad += 1
    print(f'{tag}: {status} {hits}')
print(f'{len(items)} Old strings checked, {bad} problems')
sys.exit(1 if bad else 0)
