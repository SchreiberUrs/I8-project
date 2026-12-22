"""Expand the single first-higher 3222 dual into the physical first-velocity channels."""
from B7_middle_velocity import ROOT, embedding, mod, masks, mapped, Q, product, gcd, lcm
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json

def run():
    source = ROOT / 'B7-3222-higher.json'
    cert = json.loads(source.read_bytes())['-1']
    raw = defaultdict(Q)
    for degrees, indices, (value,) in cert['dual_terms']:
        high = [embedding(k, d, False)[j] for k, d, j in zip(('mid','mid','large'), degrees, indices)]
        d = degrees[-1]
        normal_words = masks(8, 2-d)
        longitudinal_words = masks(8, 4-d)
        coordinates = mod('extra', d).C[:, indices[-1]]
        basis = [(chan,w) for chan in range(7) for w in normal_words] + [(-1,w) for w in longitudinal_words]
        assert len(coordinates) == len(basis)
        for (chan,w),q in zip(basis, coordinates):
            if not q:
                continue
            lo, orientation = mapped(w)
            sign = (-1)**(lo.bit_count()*sum(degrees[:3]))
            for (a,x),(b,y),(c,z) in product(*high):
                raw[chan,lo+(a<<8)+(b<<16)+(c<<24)] += int(q)*value*orientation*sign*x*y*z
    den = lcm(*(v.denominator for v in raw.values()))
    integers = {k:int(v*den) for k,v in raw.items() if v}
    div = gcd(*integers.values())
    row = dict(y=[], z=[], raw_scale=str(Q(den,div)))
    for (ch,w),v in sorted(integers.items()):
        if ch == -1:
            row['y'].append([w,v//div])
        else:
            row['z'].append([ch,w,v//div])
    # The two unraised k2 factors are identical, and the functional is alternating.
    for (ch,w),v in integers.items():
        a,b = (w>>8)&255,(w>>16)&255
        swap = w ^ ((a^b)<<8) ^ ((a^b)<<16)
        assert integers[ch,swap] == -(-1)**(a.bit_count()*b.bit_count())*v
    doc = dict(slot_order='raised k2, unraised k2, unraised k2, k3; B6 unit spin frame',
               flags=cert['flags'], rows=[row], inputs={p.name:sha256(p.read_bytes()).hexdigest()
               for p in (Path(__file__),source,ROOT/'B6_split_to_unit.py',ROOT/'B5_soft_harden_mid_exact.py')})
    out = ROOT/'B7-3222-velocity.json'
    out.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('3222 labelled row',len(row['y']),len(row['z']), 'flag', cert['flags']['flags'],sha256(out.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    run()
