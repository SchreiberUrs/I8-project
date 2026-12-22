"""Independent small-valence check by constructing actual coloured graph equivalence classes."""
from clebsch_colored_words import load,ROOT,ordinary,fp,word_count
from itertools import permutations,product
from functools import cache
from collections import Counter
import json
@cache
def allpaths(kind,marks,hard):
    sp='HCS' if kind in 'PG' else 'vw' if kind=='F' else '1'
    get=lambda mark:''.join('C' if x not in 'AB' else hard['AB'.index(x)] for x in mark)
    ans=[]
    for states in product(sp,repeat=len(marks)+1):
        if kind=='G' and (states[0]!='C' or states[-1]!='C'):continue
        good=True;run=0
        for a,b,m in zip(states,states[1:],marks):
            run=0 if set(m)&set('AB') else run+len(m)
            if kind!='D' and run>(2 if kind=='F' else 4):good=False;break
            if kind in 'PG' and not ordinary(a+b+get(m)):good=False;break
            if kind=='F' and not fp(a,b,get(m)):good=False;break
        if good:
            w=sum(([x,m] for x,m in zip(states,marks)),[])+[states[-1]]
            ans.append(tuple(w))
    return ans
def brute(colors,hard,pen,fam):
    n=len(colors);k=n+2-pen;canonical=set();legs=1 if fam=='G' else 3
    lens=[(k,)] if legs==1 else [(i,j,k-i-j) for i in range(k+1) for j in range(k-i+1)]
    types=lambda m:''.join('C' if x not in 'AB' else hard['AB'.index(x)] for x in m)
    lab=list(set(permutations('AB'+colors)))
    for ns in lens:
        for extra in ([None] if not pen else range(2 if fam=='G' else 0,k+2)):
            cap=[0,0]+[1]*k
            if extra is not None:cap[extra]+=1
            allmarks=set()
            for chars in lab:
                off=0;marks=[]
                for c in cap:marks.append(''.join(sorted(chars[off:off+c])));off+=c
                allmarks.add(tuple(marks))
            for left,right,*marks in allmarks:
                o=0;arr=[]
                for i,ln in enumerate(ns):
                    typ='P' if fam=='F' and i==0 else fam
                    arr.append(allpaths(typ,tuple(marks[o:o+ln]),hard));o+=ln
                for X in product(*arr):
                    back=tuple(z[::-1] for z in X)
                    if fam=='G':
                        canonical.add(min(X[0],back[0]));continue
                    if fam=='P' and not (ordinary(''.join(z[0] for z in X)+types(left)) and ordinary(''.join(z[-1] for z in X)+types(right))):continue
                    if fam=='F':
                        if not fp(X[1][0],X[2][0],X[0][0]+types(left)) or not fp(X[2][-1],X[1][-1],X[0][-1]+types(right)):continue
                        front=X;back=(back[0],back[2],back[1])
                    else:front=tuple(sorted(X));back=tuple(sorted(back))
                    canonical.add(min((left,right,front),(right,left,back)))
    return len(canonical)
def run():
    d=load(ROOT,'clebsch-colored-word-index.json');n=0
    for colors,hard,pen in product(('nn','nm'),('CC','CH'),(0,1)):
        g=brute(colors,hard,pen,'G');actual=[brute(colors,hard,pen,'P')-3*g,brute(colors,hard,pen,'F')-g,g,brute(colors,hard,pen,'D')]
        I=d['indices'][f'2,{hard.count("H")},{pen}'];ms=tuple(sorted(Counter(colors).values(),reverse=True))
        pred=[word_count({tuple(map(int,k.split(','))):v for k,v in z.items()},ms) for z in I]
        assert actual==pred,(colors,hard,pen,actual,pred)
        n+=len(actual);print(colors,hard,pen,actual)
    print('independent canonical-orbit checks',n)
if __name__=='__main__':run()

