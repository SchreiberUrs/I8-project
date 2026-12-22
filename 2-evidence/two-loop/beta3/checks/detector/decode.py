# Transcribe the seed decoders of the historical evaluators and of R222 direct222.cpp and compare,
# record by record, the factor lists (type, roles, tags) at the identity role->slot assignment.
from pathlib import Path
root=Path('/home/claude/P')
B=root/'I8-round20/round19/round18/round17/round16/round15/round14/round13/round12'
H=root/'I8-round221/structure'
raw=[list(map(int,l.split())) for l in (B/'quotient/words.txt').read_text().splitlines()]
dy=[list(map(int,l.split())) for f in ['dyads.txt','dyads-extra.txt'] for l in (B/'primitive'/f).read_text().splitlines()]
def sel(i):
    a,b,*c=map(int,(H/'short221.log').read_text().splitlines()[i].split()); return c
cr,cd=sel(4),sel(3)
cub=[list(map(int,s)) for s in ('014682356734578','045681367823457','013782345645678')]
def canon(fs): return sorted(fs)
# ---- R222 probe(g,w), identity assignment a[j]=j, p[i]=w[i]
def r222(g,w):
    sz=len(w); F=[]
    if g==0:
        r=6-2*(15-sz)
        for i in range(3): F.append(('S',(6+i,),tuple(w[sz-9+3*i:sz-6+3*i])))
        for i in range(r): F.append(('R',(i,),(w[i],)))
        for i in range(r,6,2): F.append(('M',(i,i+1),(w[(r+i)//2],)))
    elif g in (1,3):
        t=3 if g==3 else 2
        for i in range(t): F.append(('V',(),tuple(w[5*i:5*i+5])))
        if g==1:
            h=16-sz; l=1+2*h
            F.append(('U',(l,l+1,0),()))
            for j in range(h): F.append(('M',(1+2*j,2+2*j),(w[10+j],)))
            for j in range(h,6-h): F.append(('R',(j+h+3,),(w[10+j],)))
        else:
            for j in range(3): F.append(('U',(3+2*j,4+2*j,j),()))
    return canon(F)
# vector-role sets used for the inversion sign
def r222_odd(g,w):
    sz=len(w)
    if g==0: return list(range(6-2*(15-sz)))
    if g==1: return list(range(1+2*(16-sz),9))
    if g==3: return list(range(3,9))
# ---- R13 fast collect (raw), v=2*len-24
def r13(w):
    v=2*len(w)-24; F=[]; r=(6+v)//2
    for j in range(3): F.append(('S',(6+j,),tuple(w[r+3*j:r+3*j+3])))
    for j in range(v): F.append(('R',(j,),(w[j],)))
    for j in range((6-v)//2): F.append(('M',(v+2*j,v+2*j+1),(w[v+j],)))
    return canon(F), list(range(v))
# ---- R15 dual aggregate (raw), d=15-len
def r15(w):
    d=15-len(w); nv=6-2*d; F=[]
    for j in range(3):
        g=nv+d+3*j; F.append(('S',(j+6,),tuple(w[g:g+3])))
    for j in range(nv): F.append(('R',(j,),(w[j],)))
    for j in range(d): F.append(('M',(nv+2*j,nv+2*j+1),(w[nv+j],)))
    return canon(F), list(range(nv))
# ---- R14 dyad group(): record (h,u...)
def r14(rec):
    h,*u=rec; v=6-2*h; F=[('V',(),tuple(u[0:5])),('V',(),tuple(u[5:10]))]
    for j in range(v): F.append(('R',(2*h+3+j,),(u[10+h+j],)))
    for j in range(h): F.append(('M',(2*j+1,2*j+2),(u[10+j],)))
    F.append(('U',(2*h+1,2*h+2,0),()))
    return canon(F), list(range(2*h+1,9))
# ---- R16 check.cpp cubic
def r16(w):
    F=[('V',(),tuple(w[j:j+5])) for j in (0,5,10)]
    F+= [('U',(3,4,0),()),('U',(5,6,1),()),('U',(7,8,2),())]
    return canon(F), list(range(3,9))
bad=0
for i in cr:
    w=raw[i]
    a,oa=r13(w); b,ob=r15(w)
    c=r222(0,w); oc=r222_odd(0,w)
    if not (a==b==c and oa==ob==oc): bad+=1; print('raw mismatch',i)
for i in cd:
    rec=dy[i]; assert len(rec)-1==16-rec[0]
    a,oa=r14(rec); c=r222(1,rec[1:]); oc=r222_odd(1,rec[1:])
    if not (a==c and oa==oc): bad+=1; print('dyad mismatch',i,a,c)
for w in cub:
    a,oa=r16(w); c=r222(3,w); oc=r222_odd(3,w)
    if not (a==c and oa==oc): bad+=1; print('cubic mismatch',w)
print('records compared: raw',len(cr),'dyads',len(cd),'cubics',len(cub),'mismatches',bad)
print('all 285 dyad records satisfy len = 16-h:', all(len(r)-1==16-r[0] for r in dy))
print('raw lengths', sorted(set(len(w) for w in raw)))
