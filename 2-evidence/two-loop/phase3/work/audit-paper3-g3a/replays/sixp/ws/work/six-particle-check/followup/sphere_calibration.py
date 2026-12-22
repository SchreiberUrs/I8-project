"""Six-point sphere MHV calibration with the published open-string M3 matrix."""
import ast
import operator
import re
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod
from pathlib import Path

ORDERS = tuple(permutations((1, 2, 3)))
ROOT = Path(__file__).resolve().parents[1]


def bracket(a, b):
    return a[0]*b[1] - a[1]*b[0]


def matvec(matrix, vector):
    return [sum(x*y for x, y in zip(row, vector, strict=True)) for row in matrix]


def matrix_m3(masses):
    contents = (ROOT / "six-disk-matrices.txt").read_text(encoding="ascii")
    block = contents.split("M3s = ", 1)[1].split("}}", 1)[0] + "}}"
    block = re.sub(r"\s+", "", block).translate(str.maketrans({"{": "[", "}": "]", "^": "**"}))
    operations = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul}

    def evaluate(node):
        if isinstance(node, ast.List):
            return list(map(evaluate, node.elts))
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return node.value
        if isinstance(node, ast.Name) and re.fullmatch(r"s[1-6][1-6]", node.id):
            return masses[int(node.id[1])-1][int(node.id[2])-1]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -evaluate(node.operand)
        if isinstance(node, ast.BinOp):
            a, b = evaluate(node.left), evaluate(node.right)
            if isinstance(node.op, ast.Pow) and b in (2, 3):
                return a**b
            return operations[type(node.op)](a, b)
        raise ValueError(ast.dump(node))

    matrix = evaluate(ast.parse(block, mode="eval").body)
    assert len(matrix) == 6 and all(len(row) == 6 for row in matrix)
    return matrix


def sphere_point(left, right):
    assert all(sum(a[i]*b[j] for a,b in zip(left,right)) == 0 for i in range(2) for j in range(2))
    s = [[bracket(a,b)*bracket(right[i],right[j]) for j,b in enumerate(left)] for i,a in enumerate(left)]
    m = matrix_m3(s)
    kernel = [[prod(s[0][j] + sum(s[i][j] for i in a[:k] if b.index(i) < b.index(j))
                    for k,j in enumerate(a)) for b in ORDERS] for a in ORDERS]

    def parke(order):
        return Q(1, prod(bracket(left[order[k-1]], left[order[k]]) for k in range(6)))

    a = [parke((0,)+order+(4,5)) for order in ORDERS]
    b = [parke((0,)+order+(5,4)) for order in ORDERS]

    def closed(vector):
        return sum(x*y for x,y in zip(b, matvec(kernel,vector), strict=True))

    assert closed(a) == 0
    pairs = sum(s[i][j]**3 for i,j in combinations(range(6),2))
    triples = sum((s[i][j]+s[i][k]+s[j][k])**3 for i,j,k in combinations(range(6),3))
    return Q(10*pairs+3*triples,32), 2*pairs-triples, closed(matvec(m, matvec(m,a)))


def sphere_data():
    points = [((3,0),(0,3),(3,9),(-1,-8),(-4,-5),(-1,1))]
    a = ((1,2),(3,-1),(2,5))
    x,y = map(sum,zip(*a))
    points.append(tuple((3*i,3*j) for i,j in a) + tuple((3*i-2*x,3*j-2*y) for i,j in a))
    samples = []
    for left in points:
        right = tuple((e*i,e*j) for (i,j),e in zip(left,(1,1,1,-1,-1,-1)))
        result = sphere_point(left,right)
        assert sphere_point(right,left) == result
        order = (2,4,1,5,0,3)
        assert sphere_point(tuple(left[i] for i in order),tuple(right[i] for i in order)) == result
        samples.append(result)
    (a,b,u),(c,d,v) = samples
    return ((d*u-b*v)/(a*d-b*c), (a*v-c*u)/(a*d-b*c)), samples
