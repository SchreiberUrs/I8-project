import sys, json, time
import n9_fibre as F
kind=sys.argv[1]; part=int(sys.argv[2]); nparts=int(sys.argv[3])
V,H,hw,basis=F.module(kind)
items=[(w,i,v) for w,vs in sorted(basis.items()) for i,v in enumerate(vs)]
res=[]; t=time.time()
for x in range(len(items)):
  if x%nparts!=part: continue
  for y in range(x,len(items)):
    wa,ia,a=items[x];wb,ib,b=items[y]
    cols=F.product(a,b,H,None)
    if not cols: continue
    out={m:c for m,c in F.E.higher(cols).items() if m.bit_count()<12}
    res.append([x,y,list(wa),ia,list(wb),ib,len(cols),len(out)])
  print(kind,part,x,len(res),round(time.time()-t),flush=True)
json.dump(res,open(f'scan_{kind}_{part}.json','w'))
print('done',flush=True)
