# Independent decoding and exact arithmetic checks on archived R222 data (read-only).
import gzip, sys, time
import numpy as np
P='/home/claude/P/'
R222=P+'I8-round222/'
t0=time.time()
# --- stored group totals
lines=gzip.decompress(open(R222+'structure/integers222.gz','rb').read()).decode().splitlines()
assert len(lines)==21*1762, len(lines)
v=[0]*1747
fam=[None]*1747
for j in range(21):
    blk=lines[j*1762:(j+1)*1762]
    rows=blk[15:]
    assert len(rows)==1747
    for i,s in enumerate(rows):
        val,f,n,act,m=map(int,s.split())
        v[i]+=2*val
        fam[i]=(f,n) if fam[i] is None else fam[i]
        assert fam[i]==(f,n)
pos=v[:353]; mk=v[353:]
print('positive nonzero',sum(x!=0 for x in pos))
print('family codes positive',sorted(set(f for f,n in fam[:353])),'marked',sorted(set(f for f,n in fam[353:])))
print('marked nonzero',sum(x!=0 for x in mk),'zero indices',[i for i,x in enumerate(mk) if x==0])
print('mk[0]',mk[0])
# --- decode byte-plane matrices
def decode(shape,raw):
    off=0; m,n=shape; M=[]
    for i in range(m):
        w=int.from_bytes(raw[off:off+4],'little'); off+=4
        b=np.frombuffer(raw,dtype=np.uint8,count=n*w,offset=off).reshape(w,n).T.tobytes()
        M.append([int.from_bytes(b[j:j+w],'little',signed=True) for j in range(0,len(b),w)])
        off+=n*w
    assert off==len(raw)
    return M
E=decode((1383,1394),gzip.decompress(open(R222+'source/panel222.gz','rb').read()))
Kt=decode((11,1394),gzip.decompress(open(R222+'source/kernel222.gz','rb').read()))
print('decoded',time.time()-t0)
# v_m K
vk=[sum(a*b for a,b in zip(mk,col)) for col in Kt]
print('v_m K zero:',all(x==0 for x in vk))
# free block
U=list(range(1382,1392))+[1393]
J=list(range(0,1382))+[1392]
D=[[Kt[c][u] for u in U] for c in range(11)]
diag_ok=all((D[c][k]>0)==(c==k) and (c==k or D[c][k]==0) for c in range(11) for k in range(11))
print('free block diagonal positive:',diag_ok,'units mod 1009:',all(D[c][c]%1009 for c in range(11)))
print('K bits',max(abs(x).bit_length() for col in Kt for x in col),'E bits',max(abs(x).bit_length() for r in E for x in r))
# E K exact, using modular screening by several big primes then exact on all (cheap enough?)
t1=time.time()
ok=True
for c in []:
    col=Kt[c]
    for r in E:
        if sum(a*b for a,b in zip(r,col)):
            ok=False;break
    if not ok:break
print('E K == 0 exactly:',ok,'time',round(time.time()-t1,1))
# rank of E_J mod 1009
p=1009
A=np.array([[x%p for x in (r[j] for j in J)] for r in E],dtype=np.int64)
n=A.shape[0]; rank=0; det=1
for col in range(n):
    piv=None
    nz=np.nonzero(A[rank:,col])[0]
    if len(nz)==0: continue
    pr=rank+nz[0]
    if pr!=rank: A[[rank,pr]]=A[[pr,rank]]; det=-det
    det=det*A[rank,col]%p
    inv=pow(int(A[rank,col]),p-2,p)
    A[rank]=A[rank]*inv%p
    f=A[:,col].copy(); f[rank]=0
    A=(A-np.outer(f,A[rank]))%p
    rank+=1
print('rank E_J mod 1009',rank,'of',n,'det residue',det%p)
# lifts: c = K Delta^{-1} b
nine=[list(map(int,l.split())) for l in gzip.open(P+'I8-round20/classical/nine.dat.gz','rt')]
res=[r[0] for r in nine]  # field 0: stored residue, field 1: length
print('nine first row fields',nine[0][:4], 'len',len(nine))
from fractions import Fraction as F
b1=[res[i] for i in range(1382,1392)]+[0]
c1=[sum(F(b1[k],D[k][k])*Kt[k][i] for k in range(11)) for i in (1103,1393)]
c2=[F(Kt[10][i],D[10][10]) for i in (1103,1393)]
def red(q): return q.numerator*pow(q.denominator,-1,p)%p
print('c1[1103],c1[1393] mod p',[red(x) for x in c1],'c2 mod p',[red(x) for x in c2])
# full c1 reduces to stored residue vector?
c1all=[sum(F(b1[k],D[k][k])*Kt[k][i] for k in range(10)) for i in range(1392)]
print('c1 == stored residues mod p on 1392:',all(red(c1all[i])==res[i]%p for i in range(1392)))
print('total time',round(time.time()-t0,1))
