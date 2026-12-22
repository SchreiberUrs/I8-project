"""Unweighted Koerber-Sevrin eq (4.6) operator basis; no solution coefficients.
Each entity is (ordered outer covariant operators, F indices).
D=i, C=commutator of derivatives, N=[D_i,[D_j,D_k]].
"""
def F(a,b,*ops):return (tuple(ops),(a,b))
def D(i):return ('D',i)
def C(i,j):return ('C',i,j)
def N(i,j,k):return ('N',i,j,k)
BASIS=[
 [F(1,2),F(2,3),F(3,4),F(4,5),F(5,6),F(6,1)],
 [F(1,2),F(2,3),F(3,4),F(4,1),F(5,6),F(6,5)],
 [F(1,2),F(2,1),F(3,4),F(4,3),F(5,6),F(6,5)],
 [F(1,2),F(2,3,D(1),D(6),D(5)),F(3,4,D(6)),F(4,5)],
 [F(1,2),F(2,3,D(5),D(6)),F(3,4,D(6),D(1)),F(4,5)],
 [F(1,2),F(2,3,C(6,1),D(5)),F(3,4),F(5,6,D(4))],
 [F(1,2,D(4),D(5)),F(2,3),F(3,4,C(6,1)),F(5,6)],
 [F(1,2,D(6),C(4,5)),F(2,3),F(3,4,D(1)),F(5,6)],
 [F(1,2,D(6),D(5)),F(2,3,C(6,1)),F(3,4),F(4,5)],
 [F(1,2,C(6,1),D(3),D(4)),F(2,3),F(4,5),F(5,6)],
 [F(1,2,C(6,4)),F(2,3),F(4,5,C(3,1)),F(5,6)],
 [F(1,2,D(6),C(4,2),D(5),D(5),C(1,3),D(6)),F(3,4)],
 [F(1,2,D(2),D(6),C(4,1),N(5,6,3),D(5)),F(3,4)],
 [F(1,2,D(2),C(6,4),C(6,1),D(5),C(5,3)),F(3,4)],
 [F(1,2,D(2),C(6,4),D(5),C(6,1),C(5,3)),F(3,4)],
 [F(1,2,D(6),D(5),C(6,4),C(5,1),C(4,3)),F(2,3)],
 [F(1,2,D(6),D(5),C(4,2),C(6,1),C(5,3)),F(3,4)],
 [F(1,2,D(6),C(5,4),C(3,2),N(5,6,1)),F(3,4)],
 [F(1,2,C(6,1),C(2,6),C(5,4),C(5,3)),F(3,4)]
]
for entities in BASIS:
 labels=[x for ops,ab in entities for x in tuple(i for op in ops for i in op[1:])+ab]
 assert len(labels)==12 and all(labels.count(i)==2 for i in range(1,7))
