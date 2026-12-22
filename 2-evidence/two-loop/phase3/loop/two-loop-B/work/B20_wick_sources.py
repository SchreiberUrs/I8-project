"""Graded rooted Wick identity with external odd means, and CJS kernel checks supporting its application."""
import argparse
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations,product
from math import comb,factorial
import json
import subprocess
import sys
from B20_projectors import WORK,record

AW=WORK.parents[1]/'two-loop-A/work'
ODD=((0,2,-1,3),(-2,0,5,-2),(1,-5,0,4),(-3,2,-4,0))
C=((Q(2),Q(-1,3)),(Q(-1,3),Q(5,2)))
MEAN=(Q(5,4),Q(-3,7))


def plus(*polys):
    z={}
    for p in polys:
        for k,x in p.items():z[k]=z.get(k,0)+x
    return {k:v for k,v in z.items() if v}


def scale(q,d):
    return {k:q*x for k,x in d.items() if q*x}


def prepend(i,d):
    mask=1<<i
    return {m|mask:(-1)**(m&(mask-1)).bit_count()*q for m,q in d.items() if not m&mask}


@cache
def pf(word):
    if not word:return 1
    if len(word)%2:return 0
    return sum((-1)**(j-1)*ODD[word[0]][word[j]]*pf(word[1:j]+word[j+1:]) for j in range(1,len(word)))


@cache
def fermions(word,h):
    if len(set(word))<len(word):
        return {}
    out={}
    for mask in range(1<<len(word)):
        quantum=tuple(j for j in range(len(word)) if mask>>j&1)
        if len(quantum)%2:continue
        external=tuple(j for j in range(len(word)) if not(mask>>j&1))
        # Move external generators left of the quantum word, then sort them.
        inv=sum(i<j for i in quantum for j in external)
        inv+=sum(word[i]>word[j] for n,i in enumerate(external) for j in external[n+1:])
        q=(-1)**inv * h**(len(quantum)//2)*pf(tuple(word[j] for j in quantum))
        ext=sum(1<<word[j] for j in external)
        out[ext]=out.get(ext,0)+q
    return {k:x for k,x in out.items() if x}


@cache
def bosons(a,b,h):
    if min(a,b)<0:return Q()
    total=Q()
    for n in range(min(a,b)+1):
        for x in range((a-n)//2+1):
            for y in range((b-n)//2+1):
                i=a-n-2*x;j=b-n-2*y
                count=Q(factorial(a)*factorial(b),factorial(i)*factorial(j)*factorial(n)*2**(x+y)*factorial(x)*factorial(y))
                total+=count*MEAN[0]**i*MEAN[1]**j*(h*C[0][0])**x*(h*C[1][1])**y*(h*C[0][1])**n
    return total


def rooted():
    counts=[0,0];nontrivial=[0,0]
    for h in (Q(1,3),Q(2)):
        for a,b in product(range(6),repeat=2):
            if a+b>5:continue
            B=bosons(a,b,h)
            for n in range(5):
                for word in combinations(range(4),n):
                    o=fermions(word,h)
                    for i in range(2):
                        left=scale(bosons(a+(i==0),b+(i==1),h)-MEAN[i]*B,o)
                        right=scale(h*(C[i][0]*a*bosons(a-1,b,h)+C[i][1]*b*bosons(a,b-1,h)),o)
                        assert left==right;counts[0]+=1;nontrivial[0]+=bool(left)
                    for i in range(4):
                        left=plus(scale(B,fermions((i,)+word,h)),scale(-B,prepend(i,o)))
                        right=plus(*(scale(B*h*(-1)**j*ODD[i][k],fermions(word[:j]+word[j+1:],h)) for j,k in enumerate(word)))
                        assert left==right;counts[1]+=1;nontrivial[1]+=bool(left)
    return counts,nontrivial


def cjs():
    out={}
    for stem in ('free','form-inverse','projected-wick','open-vertices','source-sewing','reducible-sources'):
        script=AW/('A0005_'+stem.replace('-','_')+'.py')
        fixture=AW/('A0005-'+stem+'.json')
        p=subprocess.run([sys.executable,'-X','utf8','-B',str(script)],cwd=WORK,capture_output=True,text=True,encoding='utf-8')
        if p.returncode:raise RuntimeError(script.name,p.stderr[-1400:])
        data=json.loads(p.stdout)
        assert data==json.loads(fixture.read_bytes()),stem
        out[stem]=[sha256(script.read_bytes()).hexdigest(),sha256(fixture.read_bytes()).hexdigest()]
    return out


def calculate():
    n,q=rooted()
    return dict(rooted_tests=n,nonzero_tests=q,inputs=cjs(),
       identity='The marked free field contracts with an external mean or with one of the differentiated interaction or source legs. Odd means remain exterior variables.',
       scope='The finite tests cover rooted bosonic and Grassmann signs and six original CJS inverse/source fixtures. The general diagram identity follows by the marked-leg bijection at arbitrary valence.')


if __name__=='__main__':
    c=argparse.ArgumentParser();c.add_argument('--verify',action='store_true');v=c.parse_args()
    data=calculate();record('B20-wick-sources',data,v.verify);print(data['rooted_tests'],data['nonzero_tests'],list(data['inputs']))

