"""Five-point extremal 4D joint flag sections with full S5 and little weights."""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter
from B4_five import invariant_mass_counts
def sym(d,n,exterior=False):
    xs=range(-d,d+1,2);terms=(combinations if exterior else combinations_with_replacement)(xs,n)
    return Counter(sum(t) for t in terms)
def mult(*xs):
    z=Counter({0:1})
    for y in xs:
        u=Counter()
        for a,c in z.items():
            for b,d in y.items():u[a+b]+=c*d
        z=u
    return z[0]-z[2]
def count():
    c=[mult(sym(5,2,True),sym(4,3)),mult(sym(5,1),sym(4,4),sym(1,1)),mult(sym(4,5),sym(2,1))]
    n=c[0]-c[1]+c[2]
    mass=invariant_mass_counts(5,6);return dict(extreme_koszul_multiplicities=c,extreme=n,middle_even=mass[6],after_gram=mass[6]+n-(mass[6]-mass[2]))
if __name__=='__main__':print(count())

