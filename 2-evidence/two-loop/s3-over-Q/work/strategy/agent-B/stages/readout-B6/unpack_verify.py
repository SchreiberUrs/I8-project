#!/usr/bin/env python3
"""unpack_verify.py -- agent B (B6): unpack ../i8theta-OUT.tar.gz into OUT/ without OUT/readout.txt (the runner's own readout, which
stays unopened until my readout is written), idempotently, and verify every unpacked file byte by byte against the archive.
Usage: unpack_verify.py <budget s>     (repeat until it prints ALL VERIFIED; a list of verified names is kept in OUT-verified.txt)"""
import sys, os, tarfile, time, hashlib
t0 = time.time(); budget = float(sys.argv[1])
done = set(open('OUT-verified.txt').read().split()) if os.path.exists('OUT-verified.txt') else set()
tf = tarfile.open('../i8theta-OUT.tar.gz', 'r:gz'); n = 0; written = 0; total = 0; skipped = []
with open('OUT-verified.txt', 'a') as log:
    for m in tf:
        if not m.isfile(): continue
        if m.name == 'OUT/readout.txt': skipped.append(m.name); continue
        total += 1
        if m.name in done: continue
        if time.time() - t0 > budget: continue
        data = tf.extractfile(m).read()
        ok = os.path.exists(m.name) and os.path.getsize(m.name) == len(data) and open(m.name, 'rb').read() == data
        if not ok:
            with open(m.name + '.tmp', 'wb') as f: f.write(data)
            os.replace(m.name + '.tmp', m.name); written += 1
            ok = open(m.name, 'rb').read() == data
        assert ok, m.name
        log.write(m.name + '\n'); done.add(m.name); n += 1
print('# unpack_verify.py : files in the archive (without %s): %d ; verified now %d (rewritten %d) ; verified in all %d %s  %.0fs'
      % (skipped, total, n, written, len(done), '; ALL VERIFIED' if len(done) == total else '', time.time() - t0))
