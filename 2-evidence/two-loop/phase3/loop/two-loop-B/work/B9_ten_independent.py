"""Independently extract the recorded observations with direct exterior minors; replay the square determinant."""
from B9_ten_finish import fullframe,baseinfo,spec,profiles,pool,W,Path,sha256,json,np,P,nm,asmod
from B9_ten_raw import native
from B9_ten_joint import multiply,detmod
from B9_upper_firstjet import Jet,U,mat
from B8_nine_plane_d9 import fmpz_mat,Q
from itertools import combinations
from functools import cache
from collections import defaultdict
import gzip,sys
def verification_rows(h,c,labels,prior):
    J=Jet(h,[0]*10,0,[0]*4);free=sorted(J.vindex,key=J.vindex.get);legs=[J.raw[j] for j in free]
    d=len(free);edges=list(combinations(range(d),3));ix={s:i for i,s in enumerate(edges)}
    def orient(a):
        return (-1)**sum(i>j for p,i in enumerate(a) for j in a[p+1:])
    w=[]
    for a,b in combinations(range(4),2):
        w.append([(h[i][b] if j==a else -h[i][a] if j==b else 0)%P for i,j in legs])
    R,rc=nm(np.array(w)).rref();assert rc==6;rot=R.tolist()
    piv=[next(i for i,v in enumerate(row) if v) for row in rot]
    hardcases=[(r,j,k) for r in range(6) for j,k in combinations([i for i in range(d) if i not in piv[:r+1]],2)]
    rem=[j for j in range(d) if j not in piv]
    def det(rows):return int(fmpz_mat([list(map(int,v)) for v in rows]).det())%P
    @cache
    def sh(u,a,b):
        i,v=legs[a];j,z=legs[b];return det([h[i],U[u],U[v],U[z]]) if i==j else 0
    @cache
    def cubic():
        return {q:det((h[i],U[u],U[v],U[z])) for q,(a,b,c0) in enumerate(edges)
            for i,u in [legs[a]] for j,v in [legs[b]] for k,z in [legs[c0]] if i==j==k}
    svec=[[asmod(J.sig[r,j]) for r in range(4)] for j in range(len(J.raw))]
    @cache
    def minor(v):return det([svec[i] for i in v])
    @cache
    def spin(i,k,a):
        off=3*i;j=J.non[i]
        if k=='C':
            ans=[((),int(a[4])%P)]+[((off+x,off+y),det([h[i],a[:4],U[j[x]],U[j[y]]])) for x,y in combinations(range(3),2)]
        else:ans=[((off+x,),int(a[u])%P) for x,u in enumerate(j)]+[((off,off+1,off+2),-int(a[4])*det([h[i]]+[U[u] for u in j]))]
        return [(a,b) for a,b in ans if b%P]
    @cache
    def cov7(t):
        ans=[]
        for p in combinations(range(7),3):
            s=tuple(J.vindex.get(t[j]) for j in p)
            if None in s:continue
            other=tuple(j for j in range(7) if j not in p)
            wt=orient(other+p)*minor(tuple(t[j] for j in other))
            if wt%P:ans.append((ix[s],wt))
        return ans
    def observed(case):
        polys=[((),1)]
        for i,(typ,v,_) in enumerate(case):
            poly=spin(i,typ,v)
            if poly==[((),1)]:continue
            polys=[(s+t,a*b%P) for s,a in polys for t,b in poly if len(s)+len(t)<=7]
        row=defaultdict(int)
        for t,x in polys:
            if len(t)==7:
                for j,y in cov7(t):row[j]+=x*y
        return row
    out=[]
    for typ,num,case in labels:
        if typ=='hard':
            r,j,k=hardcases[num]
            row={ix[tuple(sorted((i,j,k)))]:orient((i,j,k))*v for i,v in enumerate(rot[r]) if v and i not in (j,k)}
        elif typ=='shear':
            u,j=divmod(num,len(rem));q=rem[j];row={}
            for a,b in combinations(range(d),2):
                if q in (a,b):continue
                val=sh(u,a,b)
                if val:row[ix[tuple(sorted((a,b,q)))]]=orient((a,b,q))*val
        elif typ=='cubic':row=cubic()
        else:row=observed(case)
        out.append(row)
    return out
def main(path,regen):
    order=json.loads((W/path).read_bytes());d=baseinfo();n=d['r'];rows=order['observations'];groups=defaultdict(list)
    for i,(typ,s,l,num) in enumerate(rows):groups[s,l].append((i,typ,num))
    M=np.zeros((len(rows),n),np.uint16)
    for (s,l),items in groups.items():
        h,c=spec(s,l);gen=pool(s,l) if l!=5 else []
        physical=[]
        if s in (53,71) and l==0:
            physical=profiles(h,c,176 if s==53 else 160,3000+s)+[gen[i] for i in order['prior_extra'].get(f'{s}L{l}',[])]
        labels=[(typ,num,gen[num] if typ=='extra' else physical[num] if typ=='physical' else None) for i,typ,num in items]
        sparse=verification_rows(h,c,labels,physical);A=np.zeros((len(items),2600),np.uint16)
        for i,r in enumerate(sparse):
            for j,x in r.items():A[i,j]=int(x)%P
        if regen:V=native(h,c,d['graphs'],f'B9-Q-independent-r{n}-{s}-{l}')
        else:
            try:V=fullframe(d,s,l)[0]
            except FileNotFoundError:V=native(h,c,d['graphs'],f'B9-Q-independent-r{n}-{s}-{l}')
        M[[i for i,_,_ in items]]=multiply(A,V.T)
        print('reconstructed',s,l,len(items),flush=True)
    det=detmod(M[:,order['graph_columns']]);assert det==order['det_mod1009']!=0
    phys=0;sol=json.loads((W/'B9-exact-common-53.json').read_bytes());xs=list(map(Q,sol['coefficients']));den=int(sol['denominator']);xx=[int(den*x) for x in xs]
    for tag,item in sol['profiles'].items():
        with gzip.open(W/(tag+'-exact.json.gz'),'rt') as st:data=json.load(st)
        for row in data['attachment']:
            assert sum(a*b for a,b in zip(row,xx))==den*row[-1];phys+=1
    for tag,plan in [('53L0-71L0-83L1-97L2-107L5-113L5',order['prior_extra']),(order['tag'],order['extra_plan'])]:
        for key,ids in plan.items():
            if not ids:continue
            s,l=map(int,key.split('L'));d0=json.loads((W/f'B9-ten-extra-exact-{s}-{l}-{tag}.json').read_bytes())
            assert d0['indices']==ids
            for a,b in zip(d0['raw_physical'],d0['attachment']):assert 10*Q(a)==Q(b);phys+=1
    out=W/'B9-ten-universal-recheck.json';out.write_text(json.dumps(dict(rank=len(M),det_mod1009=det,exact_physical=phys,
        observation_matrix_sha256=sha256(M.astype('<u2').tobytes()).hexdigest(),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),W/path,W/'B9-ten-final-basis.json',W/'B9-ten-raw-direct-minor.json')}),separators=(',',':'))+'\n')
    print('direct observation minor',det,'exact physical',phys,sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main(sys.argv[1],'--regenerate' in sys.argv)

