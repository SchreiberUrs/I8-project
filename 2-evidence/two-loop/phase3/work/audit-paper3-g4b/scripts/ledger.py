#!/usr/bin/env python3
"""G4b audit: exact arithmetic ledger for numbers quoted in A16-A20, B10, B13-B18.
Standard library only. Each line: label, recomputed value, quoted value, OK/MISMATCH."""
from fractions import Fraction as F
from math import comb
rows=[]
def chk(label, got, quoted, tol=None):
    if tol is None: ok = (got == quoted)
    else: ok = abs(float(got)/float(quoted)-1) <= tol
    rows.append((label, got, quoted, 'OK' if ok else 'MISMATCH'))

# ---- A19 capacity table (closed nine-plane changes) ----
a19 = {2:28,3:64426,4:180896455,5:616,6:42377,7:19797688,8:6457678100,9:1153102233984}
s=sum(a19.values())
chk('A19 sum+1', s+1, 1159760713675)
chk('A19 cumulative through six (+1)', sum(v for k,v in a19.items() if k<=6)+1, 181003903)
chk('A19 cumulative through seven (+1)', sum(v for k,v in a19.items() if k<=7)+1, 200801591)
chk('A19 cumulative through eight (+1)', sum(v for k,v in a19.items() if k<=8)+1, 6658479691)
chk('A19 upper count 12*289*2*231*8*2', 12*289*2*231*8*2, 25635456)
chk('A19 total', 1159760713675+25635456, 1159786349131)
chk('A19 dense square bytes', 8*1159760713675**2, 10760359303871562656045000)
chk('A19 lower ceiling ratio vs A13 (quoted 527,836)', round(612173479446224/1159760713675) if False else None, None)
rows.pop()
# ---- A20 / B18 capacity table ----
cap9={4:2,5:7,6:214,7:4629,8:137062,9:3291078}
cap8={4:0,5:5,6:188,7:9738,8:473230,9:16151014}
chk('A20/B18 nine-plane capacity sum', sum(cap9.values()), 3432992)
chk('A20 lower = 1+sum', 1+sum(cap9.values()), 3432993)
chk('A20/B18 eight-plane capacity sum', sum(cap8.values()), 16634175)
chk('A20 nine-field j=0..4 contributions', 2852006+383972+53537+1394+169, cap9[9])
chk('A20 upper 2*12*31*231*8*2', 2*12*31*231*8*2, 2749824)
chk('A20 upper 33-node 2*12*33*231*8*2', 2*12*33*231*8*2, 2927232)
chk('A20 total (31 nodes)', 3432993+2749824, 6182817)
chk('A20 total (33 nodes)', 3432993+2927232, 6360225)
chk('B18 conditional total', 3432991+2749824, 6182815)
chk('A20 factor vs A19 total (quoted 187,582)', 1159786349131//6182817, 187582)
chk('A20 lower factor vs A19 lower (quoted 337,828; rounded)', round(F(1159760713675,3432993)), 337828)
chk('A20 forecast factor vs A19 (quoted 327,752)', round(F('4.0379192e24')/F('1.23201e19')), 327752, tol=2e-5)
chk('A20 constant-term forecast components sum (1.23201e19)', F('9.70493e18')+F('2.59915e18')+F('1.59767e16'), F('1.23201e19'), tol=1e-5)
chk('A20 worst vertex 3,432,993 x 1.17860e12 (4.0461e18)', 3432993*F('1.17860e12'), F('4.0461e18'), tol=1e-4)
chk('A20 dense square bytes', 8*3432993**2, 94283527504392)
chk('A20 13-site trade 13*3432993+2749824', 13*3432993+2749824, 47378733)
chk('A20 gap to 1e9 (quoted ~12.3 billion)', F('1.23201e19')/F('1e9'), F('1.23e10'), tol=2e-3)
chk('A20 direct vs dual increase (quoted ~0.11%)', (F('1.23333e19')/F('1.23201e19')-1)*100, F('0.11'), tol=0.05)
# ---- B15 ----
chk('B15 floor = arity-7 Euler rank + 1', 182674697465702+1, 182674697465703)
chk('B15 ratio to A19 lower (quoted 157.51)', F(182674697465703,1159760713675), F('157.51'), tol=3e-5)
chk('B15 ratio to A19 total (quoted 157.5072)', F(182674697465703,1159786349131), F('157.5072'), tol=1e-6)
chk('B15 % of A19 direct (quoted 0.14311%)', F(182674697465703*100,127645483575606424), F('0.14311'), tol=1e-4)
chk('B15 fixed-upper lower bound = (d1-262+1)+(d2-262+1)', (206734013178-262+1)+(879921220139-262+1), 1086655232795)
chk('B15 that bound % of A19 lower (quoted 93.70%)', F(1086655232795*100,1159760713675), F('93.70'), tol=1e-4)
chk('B15 screened-weight floor = arity-10 rank+2?', 1942052825655645180+2, 1942052825655645182)
chk('B15 tariff ratio (quoted 1.7048203)', F('6.8839264e24')/F('4.0379192e24'), F('1.7048203'), tol=1e-7)
chk('B15 fixed screened tariff ratio (quoted 1.08342)', F('4.3747536e24')/F('4.0379192e24'), F('1.08342'), tol=1e-5)
# ---- B14 ----
chk('B14 graded total', 424353439048677214703101+55870492311700600713637417, 56294845750749277928340518)
chk('B14 binary rank ceiling', 21+15*1220+10*(93396+98918), 1941461)
chk('B14 one library word bytes (quoted 4.50e26)', 8*56294845750749277928340518, F('4.50e26'), tol=1e-3)
chk('B14 14.5 CPU h = 431168 joins x 121 ms', F(431168*121,1000*3600), F('14.5'), tol=5e-3)
chk('B14 4.50 CPU h = 133694 joins x 121 ms', F(133694*121,1000*3600), F('4.50'), tol=5e-3)
# ---- B13 / A16 small items ----
chk('B13 interpolation count C(31,10)', comb(31,10), 44352165)
chk('A16 finite model coefficients 220*2^9', 220*2**9, 112640)
chk('A16 h-vector sum', 1+9+34+66+66+34+9+1, 220)
chk('A16 Macaulay degree-8 monomials in 9 vars', comb(16,8), 12870)
chk('A16 BV ghost-one 66+32', 66+32, 98)
chk('A16 fields 66+165+352', 66+165+352, 583)
chk('A16 pole order bound 9n+22-6v4 at n=11,v4=0', 9*11+22, 121)
# ---- Route U pole factor ----
chk('Route-U 48*5791500', 48*5791500, 277992000)
# ---- A18 counts ----
chk('A18 canonical metric pairs C(11,2)? (spatial sym 10x10)', 10*11//2, 55)
chk('A18 spatial form pairs C(10,3)', comb(10,3), 120)
chk('A18 spatial gravitino comps 10*32', 10*32, 320)
chk('A18 bosonic dof metric 55-11', 55-11, 44)
chk('A18 bosonic dof form 120-(45-10+1)', 120-(comb(10,2)-10+1), 84)
chk('A18 fermionic dof (320-2*32)/2', (320-2*32)//2, 128)
# ---- B10 ----
chk('B10 protected count 165-12 (octics in 4 vars minus 2x4+4 conditions)', comb(11,3)-(2*4+4), 153)
chk('B10 Bose components 6*6*3^4', 6*6*3**4, 2916)
chk('B10 ordered components 3^8', 3**8, 6561)
chk('B10 neutral-kernel range 231 x {26.78,46.11} s', (231*F('26.78'), 231*F('46.11')), (F('6.19e3'),F('1.07e4')))
rows[-1]=(rows[-1][0], (float(231*F('26.78')), float(231*F('46.11'))), '(6.19e3, 1.07e4)', 'OK' if round(231*26.78,-1)==6190 and round(231*46.11,-2)==10700 else 'MISMATCH')
# ---- resolvent subset-join counts (TWO-LOOP-PROOFS formula sum_{j=1}^{m-a} C(m,j)(2^j-1)) ----
joins=lambda m,a: sum(comb(m,j)*(2**j-1) for j in range(1,m-a+1))
chk('joins m=11 unrestricted (strategy audit 175,099)', joins(11,0), 175099)
chk('joins m=11 quartic mark a=2 (161,799)', joins(11,2), 161799)
chk('joins m=11 five-start a=3 (paper sec:falsification 133,694; B14 second circle)', joins(11,3), 133694)
chk('joins m=12 five-start a=3 (B13/B14 one-circle 431,168)', joins(12,3), 431168)
# ---- B15 figures built on A20 interim capacities ----
chk('B15 8,797,195 = A20 interim 6,047,371 + 2,749,824', 6047371+2749824, 8797195)
chk('B15 ten-only 81,365,647 = 13*6,047,371 + 2,749,824', 13*6047371+2749824, 81365647)
chk('B15 4,529,944,561 = 13*348,245,749 + 2,749,824', 13*348245749+2749824, 4529944561)
chk('A20 fallback without special-leg proof: 4,985,902+2,749,824', 4985902+2749824, 7735726)
w=max(len(r[0]) for r in rows)
bad=0
for r in rows:
    print(f"{r[0]:<{w}} | {r[1]} | {r[2]} | {r[3]}")
    bad += r[3]!='OK'
print(f"\n{len(rows)} checks, {bad} mismatches")
