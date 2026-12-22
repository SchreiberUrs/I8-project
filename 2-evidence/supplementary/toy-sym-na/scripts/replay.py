"""Portable verification driver. Run with assertions enabled and -B."""
from pathlib import Path
from fractions import Fraction as Q
import sys,json,hashlib,subprocess,argparse
ROOT=Path(__file__).resolve().parents[1]
def hashes():
 count=0
 for line in (ROOT/'SHA256SUMS').read_text().splitlines():
  digest,name=line.split('  ',1);p=ROOT/name
  assert hashlib.sha256(p.read_bytes()).hexdigest()==digest,name;count+=1
 print('hashes',count,'passed',flush=True)
def core():
 from ward import Elim
 from cyclic9 import cyclic_dimension,cyclic_projection,delta,SparseRank,subst,momentum
 from plane_complex import restrict7
 from primitive import inverse
 coeffs=[]
 for seed in (0,1):
  data=json.loads((ROOT/'results'/f'ward-{seed}-0.json').read_text());el=Elim(0)
  for row in data['data']:assert el.add(list(map(Q,row['row'])))
  assert len(el.piv)==25
  assert all(el.piv[i]==list(map(Q,data['rref'][str(i)])) for i in range(25))
  coeffs.append([el.piv[i][-1] for i in range(19)])
 assert coeffs[0]==coeffs[1]
 c=json.loads((ROOT/'results/controls.json').read_text())
 assert coeffs[0]==list(map(Q,c['extracted_coefficients']))
 data=json.loads((ROOT/'results/ward-0-0.json').read_text());w=c['naive_STr_only_second_order_failure'];rows=[list(map(Q,r['row'])) for r in data['data']]
 assert all(sum(a[j]*b for a,b in zip(rows,w['row']))==0 for j in w['annihilated_columns'])
 assert sum(a[-1]*b for a,b in zip(rows,w['row']))==Q(w['rhs_residue'])!=0
 print('rational Ward ranks 25,25; all 19 coefficients agree; second-order omitted-term witness verified',flush=True)
 d=json.loads((ROOT/'results/cyclic9.json').read_text())
 cols=lambda name:[{int(k):v for k,v in x.items()} for x in d[name]]
 u,v,du,dv=[cols(n) for n in ('upper_columns','middle_columns','incoming','outgoing')]
 assert [cyclic_dimension(n)[0] for n in (6,7,8)]==[22,162,813]
 for n,seeds,vs in ((6,d['upper_seeds'],u),(7,d['middle_seeds'],v)):
  r=SparseRank()
  for seed,col in zip(seeds,vs):assert cyclic_projection(n,seed)==col;r.add(col)
  assert len(r.rows)==len(vs)
 for a,b in zip(u,du):assert delta(6,a)==b and not delta(7,b)
 for a,b in zip(v,dv):assert delta(7,a)==b
 r1,r2=SparseRank(),SparseRank()
 for a in du:r1.add(a)
 for a in dv:r2.add(a)
 assert (len(r1.rows),len(r2.rows))==(22,140)
 print('integer cyclic complex: 22+140=162; d squared zero',flush=True)
 pc=json.loads((ROOT/'results/plane-complex.json').read_text())
 rcols=[restrict7(x) for x in v];r=SparseRank(pc['relation_rank_prime'])
 for a in rcols:r.add(a)
 assert len(r.rows)==160
 for rel in pc['exact_relations']:
  out={}
  for j,c in rel.items():
   for k,a in rcols[int(j)].items():out[k]=out.get(k,Q(0))+Q(c)*a
  assert not any(out.values())
 r=SparseRank()
 for x in du:r.add(restrict7(x))
 assert len(r.rows)==22
 frozen=[[{int(k):c for k,c in col.items()} for col in frame] for frame in pc['outgoing_evaluations']]
 # Regenerate every five-plane outgoing read, not just its frozen rank.
 for hs,frame in zip(pc['frames'],frozen):
  images=[{j:c for j,c in enumerate(h) if c} for h in hs[:-1]]
  for x,y in zip(dv,frame):assert subst(x,7,images,5)==y
 r=SparseRank()
 for j in range(len(dv)):
  r.add({120*f+k:c for f,frame in enumerate(frozen) for k,c in frame[j].items()})
 assert len(r.rows)==138
 pm=json.loads((ROOT/'results/primitive-map.json').read_text())['five_plane'];rp=[restrict7(x) for x in du];m=[[x.get(i,0) for x in rp] for i in pm['selected_polynomial_rows']]
 inv,det=inverse(m)
 assert str(det)==pm['minor_determinant'] and inv==[[Q(x) for x in row] for row in pm['inverse']]
 print('five-plane complex: 22+138=160; polynomial identities and rational primitive verified',flush=True)
def cold():
 jobs=[('planar.py',['--n','4']),('planar.py',['--n','6']),
 ('ward.py',['--seed','0','--count','40','--rational']),
 ('ward.py',['--seed','1','--count','40','--rational']),
 ('controls.py',[]),('cyclic9.py',[]),('plane_complex.py',[]),('isotropic.py',[]),('primitive.py',[])]
 for name,args in jobs:subprocess.run([sys.executable,'-B',str(ROOT/'scripts'/name),*args],cwd=ROOT,check=True)
 print('cold regeneration passed',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['hash','core','cold']);args=ap.parse_args()
 {'hash':hashes,'core':core,'cold':cold}[args.mode]()

