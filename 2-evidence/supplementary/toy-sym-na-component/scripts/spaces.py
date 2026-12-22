"""Global component upper and residue spaces via five-bracket invariant theory."""
from symbols import *
from linear import Rank,inverse,coords
from itertools import combinations_with_replacement,product
from collections import defaultdict
from functools import lru_cache
def clean(v):return {k:c for k,c in v.items() if c}
def plus(*terms):
 out=defaultdict(int)
 for scale,v in terms:
  for k,c in v.items():out[k]+=scale*c
 return clean(out)
def mul(a,b):
 out=defaultdict(int)
 for i,x in a.items():
  for j,y in b.items():out[tuple(sorted((i,j)))]+=x*y
 return clean(out)
def lin(i):return {i:1} if i<6 else {}
def delta_z(i,j):return plus((1,lin(i)),(-1,lin(j)))
def root_uppers():
 qs=[]
 for r in (1,2,3):qs.append(plus(*[(1,mul(delta_z(i,(i+r)%7),delta_z(i,(i+r)%7))) for i in range(7)]))
 return [plus((1,qs[0]),(-1,qs[j])) for j in (1,2)]
ROOTMON=tuple(combinations_with_replacement(range(6),2))
ROOTIX={m:i for i,m in enumerate(ROOTMON)}
OFF=tuple(combinations(range(6),2));BASE=OFF[0]
ROOTB=[{pair:1,BASE:-1} for pair in OFF[1:]]
def rootrotate(f):
 out={}
 for (i,j),c in f.items():
  out=plus((1,out),(c,mul(delta_z((i+1)%7,0),delta_z((j+1)%7,0))))
 return out
def rvec(f):return {ROOTIX[k]:v for k,v in f.items()}
def rootcoords(f):
 assert all(i!=j for i,j in f) and sum(f.values())==0
 return [f.get(m,0) for m in OFF[1:]]

PAIRS=tuple(combinations(range(7),2));PI={p:i for i,p in enumerate(PAIRS)}
ALLMON=tuple(combinations_with_replacement(range(21),2))
REL={}
for a,b,c,d in combinations(range(7),4):
 REL[tuple(sorted((PI[a,b],PI[c,d])))]={
 tuple(sorted((PI[a,c],PI[b,d]))):1,
 tuple(sorted((PI[a,d],PI[b,c]))):-1}
MON=tuple(m for m in ALLMON if m not in REL);IX={m:i for i,m in enumerate(MON)}
def reduce(f):
 out=defaultdict(int)
 for k,c in f.items():
  for m,v in REL.get(k,{k:1}).items():out[m]+=c*v
 return clean(out)
def yvec(f):return {IX[k]:v for k,v in reduce(f).items()}
def fromvec(f):return {MON[k]:c for k,c in f.items()}
def unit(i):return {i:1}
def hlabel(i):return unit(i) if i<7 else {j:-1 for j in range(7)}
def signperm(xs):return (-1)**sum(xs[i]>xs[j] for i in range(len(xs)) for j in range(i+1,len(xs)))
def minor(args):
 out=defaultdict(int)
 for choice in product(*(list(a.items()) for a in args)):
  inds=[i for i,c in choice]
  if len(set(inds))<5:continue
  comp=tuple(i for i in range(7) if i not in inds);a,b=comp
  out[PI[comp]]+=signperm(inds)*(-1)**(a+b-1)*__import__('math').prod(c for i,c in choice)
 return clean(out)
def u_substitution(images):
 out=[]
 for a,b in PAIRS:
  out.append({j:(-1)**(a+b-1)*v for j,v in minor([images[k] for k in range(7) if k not in (a,b)]).items()})
 return out
def substitute(f,us):
 return reduce(plus(*[(c,mul(us[i],us[j])) for (i,j),c in f.items()]))
ROT=u_substitution([hlabel((i+1)%8) for i in range(7)])
def rotate(f):return substitute(f,ROT)
def target_projection(f):
 out={}
 for k in range(8):out=plus((1,out),((-1)**k,f));f=rotate(f)
 return reduce(out)
def evalroot_on_args(root,args):
 zs=[]
 for i in range(6):
  zs.append({j:(-1)**(i+5)*v for j,v in minor([args[k] for k in range(7) if k not in (i,6)]).items()})
 return reduce(plus(*[(c,mul(zs[i],zs[j])) for (i,j),c in root.items()]))
def attach(root,marked=False):
 out={}
 for a in range(8):
  order=[(a+j)%8 for j in range(8)];H=plus((1,hlabel(order[0])),(1,hlabel(order[1])))
  args=[H]+[hlabel(i) for i in order[2:]]
  if marked and 0 in order[2:]:
   k=1+order[2:].index(0);args=args[k:]+args[:k]
  out=plus((1,out),((-1)**a,evalroot_on_args(root,args)))
 return reduce(out)
def sparse_json(v):return {str(k):str(c) for k,c in v.items()}
def main():
 # Upper-domain dimension and simultaneous positivity by disjoint omitted pairs.
 ur=root_uppers();assert all(rootrotate(u)==u for u in ur)
 pos=[];labels=[]
 for a,b,c,d in combinations(range(7),4):
  for i,j,k,l in ((a,b,c,d),(a,c,b,d),(a,d,b,c)):
   pos.append(rvec(mul(delta_z(i,j),delta_z(k,l))));labels.append((i,j,k,l))
 rr=Rank();sel=[]
 for i,v in enumerate(pos):
  if rr.add(v):sel.append(i)
 assert len(sel)==14
 positive_reps=[coords([pos[i] for i in sel],rvec(u))[0] for u in ur]
 rootdef=[{i:c for i,c in enumerate(rootcoords(plus((1,f),(-1,rootrotate(f))))) if c} for f in ROOTB]
 rank=Rank();[rank.add(v) for v in rootdef];assert len(rank.rows)==12
 # Complete residue target: degree-two Pluecker coordinates of Gr(5,7).
 assert len(MON)==196
 for m in MON:
  f={m:1};v=f
  for k in range(8):v=rotate(v)
  assert v==f
 chars=[]
 for k in range(8):
  p=lambda r:7 if (k*r)%8==0 else -1
  chars.append((p(1)**4+3*p(2)**2-4*p(1)*p(3))//12)
 assert chars==[196,0,0,0,12,0,0,0] and sum((-1)**k*x for k,x in enumerate(chars))//8==26
 rank=Rank();yb=[];seeds=[]
 for m in MON:
  f=target_projection({m:1});v=yvec(f)
  if rank.add(v):yb.append(v);seeds.append(m)
  if len(yb)==26:break
 assert len(yb)==26
 ds=[yvec(attach(u)) for u in ur]
 dcoords=[coords(yb,v)[0] for v in ds]
 D=[[dcoords[j][i] for j in range(2)] for i in range(26)]
 piv=next((i,j) for i,j in combinations(range(26),2) if det([D[i],D[j]]))
 inv,dminor=inverse([D[i] for i in piv]);separators=[]
 for j in range(26):
  if j in piv:continue
  coeff=[sum(D[j][a]*inv[a][b] for a in range(2)) for b in range(2)]
  row=[Q(int(k==j)) for k in range(26)]
  for i,c in zip(piv,coeff):row[i]-=c
  assert all(sum(row[k]*D[k][a] for k in range(26))==0 for a in range(2))
  separators.append(row)
 assert len(separators)==24
 # Rooted attachment is evaluated before imposing the soft-gluon root identity.
 marked=[yvec(attach(f,True)) for f in ROOTB];rank=Rank();[rank.add(v) for v in marked]
 mrank=len(rank.rows)
 _,marked_minor=inverse([[v.get(i,0) for v in marked] for i in rank.pivots])
 assert mrank==14
 rr=Rank();defrows=[]
 for i in range(14):
  if rr.add({j:rootdef[j].get(i,0) for j in range(14)}):defrows.append(i)
 assert len(defrows)==12
 combined=[]
 for a,b in zip(marked,rootdef):
  combined.append(dict(a)|{196+k:b.get(i,0) for k,i in enumerate(defrows) if b.get(i,0)})
 rank=Rank();[rank.add(v) for v in combined];assert len(rank.rows)==14
 cpiv=rank.pivots
 ci,cm=inverse([[v.get(i,0) for v in combined] for i in cpiv])
 cann=[]
 for k in range(208):
  if k in cpiv:continue
  coeff=[sum(Q(combined[a].get(k,0))*ci[a][b] for a in range(14)) for b in range(14)]
  row={k:Q(1)}
  for i,c in zip(cpiv,coeff):
   if c:row[i]=-c
  assert all(sum(c*v.get(i,0) for i,c in row.items())==0 for v in combined)
  cann.append(row)
 assert len(cann)==194
 # Exact comparison with direct five-bracket wave evaluations.
 for seed in range(4):
  hs=fixture(8,seed);us=[]
  for a,b in PAIRS:us.append((-1)**(a+b-1)*det([hs[k] for k in range(7) if k not in (a,b)]))
  actual=[sum(c*us[i]*us[j] for (i,j),c in attach(u).items()) for u in ur]
  assert actual==attachment(hs)
 out={'upper_raw':21,'upper_positive_marked':14,'upper_cyclic':2,'soft_root_rank':12,
 'positive_generators':[labels[i] for i in sel],'upper_positive_representations':[[str(x) for x in row] for row in positive_reps],
 'root_defect':[sparse_json(v) for v in rootdef],
 'target_raw_monomials':231,'Pluecker_relations':35,'target_unmarked_before_cyclicity':196,
 'target_cyclic_character':chars,'target_cyclic_dimension':26,
 'target_basis_seeds':seeds,'target_basis':[sparse_json(v) for v in yb],
 'attachment_raw':[sparse_json(v) for v in ds],'attachment_coordinates':[[str(x) for x in row] for row in D],
 'attachment_rank':2,'attachment_pivot_rows':piv,'attachment_minor':str(dminor),
 'separator_dimension':24,'separators':[[str(x) for x in row] for row in separators],
 'lower_source':[0]*26,'separator_source_pairings':[0]*24,
 'rooted_attachment':[sparse_json(v) for v in marked],'rooted_attachment_rank':mrank,'rooted_attachment_exact_minor':str(marked_minor),
 'combined_rooted_map_rank':14,'combined_target_dimension':208,'combined_left_kernel_dimension':194,
 'combined_independent_defect_rows':defrows,'combined_pivot_rows':cpiv,'combined_exact_minor':str(cm),
 'combined_annihilators':[sparse_json(v) for v in cann],
 'note':'Combined target is the complete raw 196-dimensional residue space plus 12 independent root-defect coordinates. All combined source coordinates vanish.'}
 (ROOT/'results/spaces.json').write_text(json.dumps(out,indent=2))
 print('upper 21 -> 14 -> 2; target 231-35 -> 26; attachment rank2; separator dimension24; source0',flush=True)
 print('marked attachment rank',mrank,'combined rank14; attachment minor',dminor,flush=True)
if __name__=='__main__':main()

