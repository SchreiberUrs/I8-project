"""Closed sphere at order zeta(3)^2 via the published six-point disk matrix."""
from itertools import permutations
from fractions import Fraction as F
from math import prod
from pathlib import Path
import re
from six_check import LAM,TIL,matrix,cubics,det,SIGN
ORD = list(permutations((1,2,3)))

from functools import cache
import ast

@cache
def disk_syntax(filename,label):
    with Path(__file__).with_name(filename).open() as stream:
        source=stream.read(55000)
    block=source.split(label+" = ",1)[1].split("}}",1)[0]+"}}"
    tokens=re.findall(r's[1-6]{1,2}|\d+|[-+*^(){},]|\S',block)
    syntax="".join({"{":"[","}":"]","^":"**"}.get(token,token) for token in tokens)
    return ast.parse(syntax,mode="eval").body

def disk_matrix(filename,label,sub):
    # Only integer-polynomial operations and known invariant names are accepted.
    def value(n):
        if isinstance(n,ast.List): return [value(x) for x in n.elts]
        if isinstance(n,ast.Name): return sub[n.id]
        if isinstance(n,ast.Constant) and type(n.value)==int: return n.value
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,ast.USub): return -value(n.operand)
        if isinstance(n,ast.BinOp):
            a,b=value(n.left),value(n.right)
            if isinstance(n.op,ast.Add): return a+b
            if isinstance(n.op,ast.Sub): return a-b
            if isinstance(n.op,ast.Mult): return a*b
            if isinstance(n.op,ast.Pow) and b in (2,3): return a**b
        raise ValueError(ast.dump(n))
    return value(disk_syntax(filename,label))

def m3(s):
    sub={f"s{i+1}{j+1}":s[i][j] for i in range(6) for j in range(6)}
    m=disk_matrix("six-disk-matrices.txt","M3s",sub)
    assert len(m)==6 and all(len(r)==6 for r in m)
    return m

def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))
def matvec(m,x):
    return [dot(row,x) for row in m]
def kernel(s):
    return [[prod(s[0][j]+sum(s[i][j] for i in a[:k] if b.index(i)<b.index(j))
                  for k,j in enumerate(a)) for b in ORD] for a in ORD]
def parke(l,o):
    return F(1,prod(det(l[o[k-1]],l[o[k]]) for k in range(6)))

def sphere_mhv(l,t):
    """Return the M3 squared coefficient in units of its four-point stu seed."""
    s=matrix(l,t)
    M=m3(s)
    K=kernel(s)
    A=[parke(l,(0,)+o+(4,5)) for o in ORD]
    B=[parke(l,(0,)+o+(5,4)) for o in ORD]
    assert dot(B,matvec(K,A))==0
    return dot(B,matvec(K,matvec(M,matvec(M,A))))

def second_point():
    a=((1,2),(3,-1),(2,5))
    x,y=map(sum,zip(*a))
    l=tuple((3*i,3*j) for i,j in a)+tuple((3*i-2*x,3*j-2*y) for i,j in a)
    return l,tuple(tuple(si*i for i in v) for si,v in zip(SIGN,l))

def sphere_cubic():
    rows=[]
    for l,t in ((LAM,TIL),second_point()):
        a,b,_=cubics(matrix(l,t))
        rows.append((a,b,sphere_mhv(l,t)))
    (a,b,u),(c,d,v)=rows
    pair=((u*d-v*b)/(a*d-b*c),(a*v-c*u)/(a*d-b*c))
    # Independent external label ordering and anti-MHV copy at the specified point.
    l=tuple(LAM[i] for i in (2,4,1,5,0,3))
    t=tuple(TIL[i] for i in (2,4,1,5,0,3))
    assert sphere_mhv(l,t)==rows[0][2]
    assert sphere_mhv(t,l)==rows[0][2]
    return pair

if __name__=="__main__":
    print(*sphere_cubic())
