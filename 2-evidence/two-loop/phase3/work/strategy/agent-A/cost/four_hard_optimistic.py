"""Optimistic screen for an arbitrary nonzero four-leg polarization on the hard quadruple."""
from itertools import combinations_with_replacement
from math import prod
import json
from price_root_profiles import COST
from four_hard_soft_limit import load_values
v=load_values()
types=sorted(set(z for pat in v for z in pat))
four=[s for s in combinations_with_replacement(types,4) if sum(q for f,q in s)==0]
(COST/"four-hard-optimistic.json").write_text(json.dumps(dict(valid=[dict(profile=q) for q in four])),"ascii")
print(len(four))
