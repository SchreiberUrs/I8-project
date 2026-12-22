"""Track D, INSTR-D-0006: end-to-end check of the Gram-space generator d6_gen.py. The run
   python3 -B d6_gen.py p1p1 gauge1 test      (graphs listed in part_test.txt: x|y and C|x)
regenerates two [P1P1] graphs with the tau kernel, Gram-space points and the new verification; this script compares the
resulting exact integer polynomials and metadata with the stored D5 file d5_numer_p1p1_gauge1.json.
Run: python3 -B d6_gen_check.py"""
import json, hashlib
a = json.load(open('d6_numer_p1p1_gauge1_test.json'))['graphs']; b = json.load(open('d5_numer_p1p1_gauge1.json'))['graphs']; ok = True
for k in sorted(a):
    pa = {tuple(m): int(c) for m, c in a[k]['poly']}; pb = {tuple(m): int(c) for m, c in b[k]['poly']}
    meta = all(a[k][f] == b[k][f] for f in ['index', 'sign', 'scale', 'map', 'degree']); same = (pa == pb) and meta; ok &= same
    print(k, 'terms', len(pa), 'D6 generator == stored D5 polynomial and metadata (exact integers):', same)
print('ALL AGREE' if ok else 'MISMATCH')
