"""Read-only independent rational assembly and hash verification for the B6 report."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json,sys
W=Path(__file__).resolve().parent
M=W/'B6-certificate.json'
def obj(name):return json.loads((W/name).read_bytes())
def digest(path):return sha256(path.read_bytes()).hexdigest()
def inputs():
    paths={Path(__file__).resolve(),W/'B4-certificate.json',W/'B5-input-sha256.json'}
    for pattern in ('B6*.py','B6*.json','B6*.npy','B6*.ll','B6*.dll','B5*.py','B5*.json','B4*.py'):
        paths.update(W.glob(pattern))
    paths.discard(M)
    for mf in ('B6-physical-inputs.json','B6-six-tail-system.json'):
        rr=obj(mf);rr=rr.get('inputs',rr)
        for fn,h in rr.items():
            p=Path(fn);assert digest(p)==h,p;paths.add(p)
    for mf in ('B6-A-snapshot.json','B6-A-supplement.json','B6-A-native.json'):
        for n,rec in obj(mf).items():
            p=W/n;assert digest(p)==rec['sha256'],p;paths.add(p)
    a=W.parents[1]/'two-loop-A'
    for n in ('A0010-3330-reference-0.json','A0010-3330-reference-1.json','A0010-residual.json'):
        paths.add(a/'work'/n)
    for n in ('NOTE-A-0010-1.md','NOTE-A-0010-21.md','REPORT-A-0010.md'):
        paths.add(a/'outbox'/n)
    memo=Path(str(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-05/plea/work/research-18h/project/work/continuation-until-notice-2026-11-04/memo35/i8-memo35-higher-sectors/memo35.md'))
    assert digest(memo)=='92c80794f9385b47a7cb9dfc59539fa5414a96a3d19fcb446f2afbc74cb9e4c7'
    paths.add(memo)
    return {str(p.relative_to(W) if p.is_relative_to(W) else p):digest(p) for p in sorted(paths)}
def eliminate(a,b):
    a=[[Q(x) for x in row]+[Q(y)] for row,y in zip(a,b)]
    for j in range(len(b)):
        i=next(i for i in range(j,len(b)) if a[i][j]);a[i],a[j]=a[j],a[i]
        v=a[j][j];a[j]=[x/v for x in a[j]]
        for i in range(len(b)):
            if i!=j:
                v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[j])]
    return [r[-1] for r in a]
def matrix(group):
    contacts=obj(f'B6-{group}-rational-dual-0.json')['values'].copy()
    if group=='3111':
        for key,u in obj('B6-3111-rational-dual-peer-0.json')['values'].items():
            if key in contacts:assert contacts[key]['v']==u['v'] and contacts[key]['dir']==u['dir']
            contacts[key]=u
    poles=obj(f'B6-{group}-Q-poles-0.json')['values']
    assert set(contacts)==set(poles) and len(poles)=={'3111':48,'3321':54}[group]
    kappa=(1,3,1,1) if group=='3111' else (1,3,3,2)
    result=[[Q(0)]*9 for _ in range(2)]
    for j,k in enumerate(kappa,3):
        power=4-k
        ts=sorted({int(s.split('/')[1]) for s in contacts if s.startswith(f'{j}/')})
        powers=list(range(power%2,5,2))
        assert len(powers)==len(ts)
        weights=eliminate([[t**n for t in ts] for n in powers],[int(n==power) for n in powers])
        for t,mu in zip(ts,weights):
            for i in range(7):
                if i==j:continue
                key=f'{j}/{t}/{i}';u=contacts[key]['v'];v=poles[key]['values']
                for b in range(2):
                    for sector in range(2):
                        for h,x in enumerate(u[b][sector]):result[b][h]+=mu*Q(x)
                        result[b][-1]+=mu*Q(v[b][sector])
    if group=='3321':
        flag=obj('B6-3321-wall-correction.json')['flags'][0]
        for b in range(2):
            result[b][-1]+=sum(Q(h[b]) for h in flag['by_hard'])
            result[b]=[x/flag['C'] for x in result[b]]
    else:
        assert len(obj('B6-3111-wall.json')['excluded'])==35
        assert all(12*x==7*y for x,y in zip(*result))
    saved=obj(f'B6-{group}-rational-reads-0.json')
    assert result==[[*map(Q,row),Q(g)] for row,g in zip(saved['homogeneous'],saved['GX'])]
    nums=(0,12,2,8,0,-5,0,-8)
    assert all(sum(x*n for x,n in zip(row,nums))==504*row[-1] for row in result)
    return result
def main():
    current=inputs()
    if '--record' not in sys.argv:assert obj(M.name)==current,'Input mismatch'
    b=matrix('3321');c=matrix('3111');rows=[*b,c[0]]
    piv=[[row[i] for i in (1,2,3)] for row in rows]
    from itertools import permutations
    det=sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*piv[0][p[0]]*piv[1][p[1]]*piv[2][p[2]] for p in permutations(range(3)))
    assert det==Q(-32520160641024,5)
    assert [2*x+y for x,y in zip(*b)]==[0,-6048,0,0,0,0,0,0,-144]
    if '--record' in sys.argv:M.write_text(json.dumps(current,indent=1)+'\n')
    print('Verified',len(current),'hashes, 102 rational roots, both fills, redundant labels, mixed relation and determinant',det)
if __name__=='__main__':main()
