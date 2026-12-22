"""Track D, INSTR-D-0007: merge the per-part numerator files d7_numer_<piece>_<case>_<part>.json into d7_numer_<piece>_<case>.json
(canonical JSON, sorted keys; same layout as d5_gen.py output).  Run: python3 -B d7_merge.py PIECE CASE PART [PART ...]"""
import sys, json, hashlib
piece, case, parts = sys.argv[1], sys.argv[2], sys.argv[3:]
ds = [json.load(open(f'd7_numer_{piece}_{case}_{p}.json')) for p in parts]
g = {}
for d in ds:
    assert d['piece'] == piece and d['case'] == case and d['H'] == ds[0]['H'] and d['msign'] == ds[0]['msign']
    assert not (set(g) & set(d['graphs'])); g.update(d['graphs'])
canon = json.dumps(dict(piece=piece, case=case, H=ds[0]['H'], msign=ds[0]['msign'], graphs=g), sort_keys=True)
open(f'd7_numer_{piece}_{case}.json', 'w').write(canon)
print(piece, case, 'graphs', len(g), 'terms', sum(v['nterms'] for v in g.values()), 'primes', sorted({len(v['primes']) for v in g.values()}),
      'sha256:', hashlib.sha256(canon.encode()).hexdigest())
