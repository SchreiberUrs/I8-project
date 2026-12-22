"""Independent re-check (audit-note-4-15) of the graded identities in note-4-15.
Free graded-commutative algebra on generators with form degrees; d is a degree-+1
left derivation defined on generators. Odd generators anticommute and square to zero.
Run: python -I -B recheck_identity.py"""
from fractions import Fraction as Q

deg = {'a':3,'R':4,'A':4,'M':7,'E':8,'F':4,'C':3,'g':4}
# Off-shell definitions: R := A - d a ; E := dM + 1/2 F F ; dC = F ; dF = dg = dE = 0
dgen = {'a': {('A',):Q(1), ('R',):Q(-1)},
        'C': {('F',):Q(1)},
        'M': {('E',):Q(1), ('F','F'):Q(-1,2)},
        'F': {}, 'g': {}, 'E': {}}

def normal(mono):
    m = list(mono); sign = 1
    for i in range(len(m)):
        for j in range(len(m)-1-i):
            x, y = m[j], m[j+1]
            if x > y:
                if deg[x]%2 and deg[y]%2: sign = -sign
                m[j], m[j+1] = y, x
    for i in range(len(m)-1):
        if m[i]==m[i+1] and deg[m[i]]%2: return 0, None
    return sign, tuple(m)

def add(p, mono, c):
    s, n = normal(mono)
    if s:
        p[n] = p.get(n, Q(0)) + s*c
        if p[n] == 0: del p[n]

def poly(*terms):
    p = {}
    for c, mono in terms: add(p, tuple(mono), Q(c))
    return p

def d(p):
    out = {}
    for mono, c in p.items():
        sign = 1
        for i, x in enumerate(mono):
            for m2, c2 in dgen[x].items():
                add(out, mono[:i] + m2 + mono[i+1:], sign*c*c2)
            if deg[x]%2: sign = -sign
    return out

def plus(*ps):
    out = {}
    for p in ps:
        for m, c in p.items(): add(out, m, c)
    return out

def mul(p, q):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items(): add(out, m1+m2, c1*c2)
    return out

def onshell(p, ideal=('E','R')):
    return {m:c for m,c in p.items() if not any(x in m for x in ideal)}

H = poly((1,'M'), (Q(1,2),'FC'))
assert d(H) == poly((1,'E')); print('PASS dH = E (off shell)')
assert d(poly((Q(1,2),'gFC'))) == poly((Q(1,2),'gFF')); print('PASS dZ = gFF/2  (ST 4.13)')
assert onshell(d(poly((-1,'Mg')))) == poly((Q(1,2),'gFF')); print('PASS dK = gFF/2 mod E  (ST 4.14)')
assert plus(poly((Q(1,2),'gFC')), poly((1,'Mg'))) == mul(poly((1,'g')), H); print('PASS Z-K = g H  (ST 4.15)')
lhs = mul(poly((1,'A')), H)
rhs = plus(d(mul(poly((1,'a')), H)), poly((1,'aE')), mul(poly((1,'R')), H))
assert lhs == rhs; print('PASS A H = d(a H) + a E + R H (off shell; note eq. 3)')
bad = plus(d(mul(poly((1,'a')), H)), poly((-1,'aE')), mul(poly((1,'R')), H))
assert bad != lhs; print('PASS sign of aE is +, as stated (deg a = 3)')
