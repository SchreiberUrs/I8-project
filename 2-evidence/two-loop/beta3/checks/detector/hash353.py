# Rebuild the input records of R222 direct222.py (lines 13-37) independently, read-only.
import gzip, hashlib
from pathlib import Path
root=Path('/home/claude/P')
R=root/'I8-round20'
B=R/'round19/round18/round17/round16/round15/round14/round13/round12'
H=root/'I8-round221/structure'
probe=[l.split()[:64] for l in gzip.open(R/'sign/probe.gz','rt').read().splitlines()[-262:]]
weights=(H/'short.txt').read_text().split()
X=[' '.join([w]+p) for w,p in zip(weights,probe)]
raw=[l.split() for l in (B/'quotient/words.txt').read_text().splitlines()]
dy=[l.split() for f in ['dyads.txt','dyads-extra.txt'] for l in (B/'primitive'/f).read_text().splitlines()]
def sel(i):
    a,b,*cols=(H/'short221.log').read_text().splitlines()[i].split(); return int(a),int(b),list(map(int,cols))
nr,pr,cr=sel(4); nd,pd,cd=sel(3)
print('raw sel',nr,pr,len(cr),'dyad sel',nd,pd,len(cd))
cub=[list(s) for s in ('014682356734578','045681367823457','013782345645678')]
words=[(0,raw[i]) for i in cr]+[(1,dy[i][1:]) for i in cd]+[(3,w) for w in cub]
for g,v in words: X.append(' '.join([str(g),str(len(v))]+list(v)))
s=('\n'.join(X[262:615])+'\n').encode('ascii')
print(len(X), hashlib.sha256(s).hexdigest())
print('first raw record:',X[262]); print('first dyad record:',X[262+121]); print('cubic:',X[612])
