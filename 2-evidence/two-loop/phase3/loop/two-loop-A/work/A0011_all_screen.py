"""Project all eight stationary sextics and the GX polynomial on the B1 perpendicular channel."""
from A0011_all_normal import calc,make
import A0011_radial_screen as s
from A0011_higher_blocks import read,W,P,choices
from A0011_radial_screen import orders,controls,digest,robust,nmod_mat
from functools import cache
from pathlib import Path
from itertools import product
from math import factorial,comb,prod
import json,sys
def polar(j,i,t,d,shift):
    m=orders(j,i);n=sum(m);v=[0]*9
    for h in product(*(range(x+1) for x in m)):
        controls();cs=tuple(a+b for a,b in zip(shift,h));r=calc(j,i,cs,t,tuple(d),n)
        w=prod(comb(a,b) for a,b in zip(m,h))*(-1)**(n-sum(h))
        v=[(a+w*b)%P for a,b in zip(v,r)]
    norm=pow(prod(map(factorial,m)),-1,P)
    return [a*norm%P for a in v]
def main(j):
    fp=W/f'A0011-B1-normal-all-{j}.json'
    inp=[Path(__file__),W/'A0011_all_normal.py',W/'A0011_normal_radial.py',W/'A0011-all-normal-finite-6-0.json',
         W/'A0011-normal-symbol.json',W/'A0011_velocity_native.py']
    sig={p.name:digest(p) for p in inp};r=read(fp) if fp.exists() else dict(inputs=sig,prime=P,roots={});assert sig==r['inputs']
    def save():
        tmp=fp.with_suffix('.temp');tmp.write_text(json.dumps(r,separators=(',',':')));robust(tmp,fp)
    ts=choices(j);vs=[]
    for t,d in ts:
        ss=[0]*9
        for i in range(7):
            if i==j:continue
            key=f'{t}/{i}'
            if key not in r['roots']:
                v=polar(j,i,t,d,(2,3,5,7));c=read(W/f'A0011-B1-normal-central-{j}.json')['roots'][key]['projected']
                assert v[:2]==c,(j,key,c,v)
                if i==0 and t==1:assert polar(j,i,t,d,(7,5,3,2))==v
                r['roots'][key]=dict(direction=d,projected=v);save();print(j,key,v,flush=True)
            ss=[(a+b)%P for a,b in zip(ss,r['roots'][key]['projected'])]
        vs.append(ss)
    A=nmod_mat([[t**k for k in range(4)] for t,d in ts[:4]],P);coef=A.inv()*nmod_mat(vs[:4],P)
    assert nmod_mat([[ts[-1][0]**k for k in range(4)]],P)*coef==nmod_mat(vs[4:],P)
    r['angular_coefficients']=[list(map(int,row)) for row in coef.tolist()];r['projected']=r['angular_coefficients'][2 if j==6 else 1];save()
if __name__=='__main__':main(int(sys.argv[1]))
