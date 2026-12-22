"""Test how much even the slotwise low-mode-vanishing cochains can move.
A word whose momentum-only slots cover the eight nonpivot labels differentiates
every input field strength. Its CE differential need not be relative.
"""
import gzip,json,random,sys,time,zipfile
import numpy as np
import absolute_boundary as ab
import extended_boundary as ex
from project_rows import kernel,mod
P=ab.P
def main():
    fixed,h,a,cov,_=ab.load()
    with zipfile.ZipFile(ab.D9.parents[2]/"order3-centered-separation/order3-centered-separation.zip") as z:
        aff=json.loads(gzip.decompress(z.read("morning-affine-tests.json.gz")))["rows"]
    L=np.array([[int(x)%P for x in t["coeff"]] for t in aff]);lifts=np.array([[mod(x) for x in r] for r in fixed["primitive_upper_columns"]])
    rows=kernel(lifts.T)[1]@L%P
    prep=ab.setup(h,a);extra=[ex.prepare_basis(h,a,i) for i in range(8)]
    image=np.zeros((32,0),dtype=np.int64);winners=[]
    def add(w,v):
        nonlocal image
        R=rows@v%P;new=np.column_stack([image,R])
        if len(kernel(new)[0])>image.shape[1]:
            image=new;winners.append(dict(word=w,column=v.tolist(),projected=R.tolist(),separating_read=int(cov@v%P)))
    r=random.Random(93272)
    for family,howmany in [(4,80),(3,90)]:
        for j in range(howmany):
            while True:
                w=([sorted(r.sample(range(8),j)) for j in [3,4,4]] if family==4 else
                   [sorted(r.sample([i for i in range(8) if i!=6],2)),sorted(r.sample(range(7),2)),sorted(r.sample(range(8),3)),sorted(r.sample(range(8),4))])
                if len(set(sum(w,[])))==8:break
            add(w,(ab.column(w,prep) if family==4 else ex.column(w,extra)))
            if image.shape[1]==32:break
        print("family",family,"columns tried",j+1,"cumulative rank",image.shape[1],flush=True)
        if image.shape[1]==32:break
    report=dict(prime=P,rank=image.shape[1],entries=winners)
    (ab.HERE/("horizontal-"+str(P)+".json")).write_text(json.dumps(report,separators=(",",":"))+"\n",encoding="ascii")
if __name__=="__main__":main()
