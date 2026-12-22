"""Independent exact controls and literature comparison after Ward extraction."""
from ward import *
def solution(seed=0):
 d=json.loads((ROOT/'results'/f'ward-{seed}-0.json').read_text())
 return [Q(d['rref'][str(i)][-1]) for i in range(19)]
def fourpoint():
 ls=[(1,0),(0,1),(1,1),(1,2)];ts=[(-3,-4),(-5,-7),(1,1),(2,3)]
 ps=[outer(l,t) for l,t in zip(ls,ts)];count=0;ev=Evaluator(4);co=solution();ratio=None
 for st in product([0,15]+list(SCALARS),repeat=4):
  if not all(sum(s>>A&1 for s in st)==2 for A in range(4)):continue
  w=wardrow(ls,ts,st)[0];es=pols(ls,ts,st)
  a1=Poly(list(zip(ps,es))).vertex(V4)/6
  expect=Q(16,6)*Q(bracket(ts[2],ts[3])**2,bracket(ls[0],ls[1])**2)*w
  assert a1==expect
  a2=sum(c*v for c,v in zip(co,ev.rational(perturbiner(ps,es))))
  if w:
   if ratio is None:ratio=a2/w
   assert a2==ratio*w
  else:assert a2==0
  count+=1
 Poly.power.cache_clear();Poly.trace.cache_clear();Poly.mon.cache_clear()
 return {'F4_state_checks':count,'order_two_four_point_state_checks':count,'order_two_superamplitude_ratio':str(ratio)}
def barevectors(ps,es):
 n=len(ps);return [add(*(ps[(s+j)%n] for j in range(le))) for s in range(n) for le in range(1,n+1)]+[es[s] if le==1 else (0,)*D for s in range(n) for le in range(1,n+1)]
def elimination_witness(rows,columns):
 # RREF with an exact tracked linear functional on the original equations.
 piv={}
 for i,row in enumerate(rows):
  v=[Q(row[j]) for j in columns]+[Q(row[-1])];w=[Q(int(i==j)) for j in range(len(rows))]
  for k,(rr,ww) in sorted(piv.items()):
   x=v[k]
   if x:v=[a-x*b for a,b in zip(v,rr)];w=[a-x*b for a,b in zip(w,ww)]
  k=next((j for j,x in enumerate(v[:-1]) if x),None)
  if k is None:
   if v[-1]:
    lcm=math.lcm(*(x.denominator for x in w));ints=[int(x*lcm) for x in w];g=math.gcd(*ints);ints=[x//g for x in ints]
    assert all(sum(Q(row[j])*x for row,x in zip(rows,ints))==0 for j in columns)
    residue=sum(Q(row[-1])*x for row,x in zip(rows,ints));assert residue
    return {'row':ints,'rhs_residue':str(residue),'annihilated_columns':columns}
   continue
  x=v[k];piv[k]=([a/x for a in v],[a/x for a in w])
 raise AssertionError('Expected second-order failure when derivative/commutator terms are omitted.')
def main():
 co=solution();assert solution(1)==co
 literature=list(map(Q,['16/3','-2','1/6','-8/3','-4/3','8/3','4','8/3','8/3','8/3','4/3','2/45','8/45','4/45','4/15','8/45','8/45','8/45','4/45']))
 assert co==literature
 ev=Evaluator();ls,ts,ps=fixture(0);es=pols(ls,ts,(3,12,5,10,9,6))
 gauges=[]
 for k in range(6):
  ee=list(es);ee[k]=ps[k];vals=ev.rational(perturbiner(ps,ee));assert not any(vals);gauges.append(list(map(str,vals)))
 permutations_to_check=[tuple(range(6)),(0,2,1,3,4,5)]
 colours=[]
 for order in permutations_to_check:
  pp=[ps[i] for i in order];ee=[es[i] for i in order];vals=ev.rational(barevectors(pp,ee))
  groups=[sum(co[i]*vals[i] for i in inds) for inds in (range(3),range(3,11),range(11,19))]
  colours.append({'order':[i+1 for i in order],'groups':list(map(str,groups)),'total':str(sum(groups))})
 assert colours[0]['groups'][0]==colours[1]['groups'][0]
 assert colours[0]['total']!=colours[1]['total']
 d=json.loads((ROOT/'results/ward-0-0.json').read_text());rows=[x['row'] for x in d['data']]
 naive=elimination_witness(rows,[0,1,2]+list(range(19,25)))
 out={'literature_vector_equals_extracted':True,'extracted_coefficients':list(map(str,co)),
 'two_rational_frames_equal':True,'rational_gauge_zeros':gauges,'colour_contact':colours,
 'naive_STr_only_second_order_failure':naive,'fourpoint':fourpoint()}
 (ROOT/'results/controls.json').write_text(json.dumps(out,indent=2))
 print('19 literature matches; 114 rational gauge zeros; 168+168 four-point checks; non-STr colour witness; naive truncation rejected.',flush=True)
 print('colours',colours,flush=True)
if __name__=='__main__':main()

