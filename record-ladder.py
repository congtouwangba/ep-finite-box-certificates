#!/usr/bin/env python3
"""Certify the first-minimum record ladder from 2^8192 through 2^8196."""
import itertools
import json
import math
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
arith = runpy.run_path(str(HERE / "independent-verifier.py"))
cross, dot, lin = (arith[k] for k in ("cross", "dot", "lin"))
cert = json.loads((HERE / "b8192-certificate.json").read_text())
if cert["heightPowerOfTwo"] != 8192:
    raise ValueError("expected the H=2^8192 certificate")
H = 1 << 8192
limit = 16 * H
U = [[int(x) for x in u] for u in cert["U"]]
incumbent = tuple(map(int, cert["anchorCoordinates"][0]))
assert abs(dot(U[0], cross(U[1], U[2]))) == 1
assert max(map(abs, lin(incumbent, U))) <= H

M = 1 << 24768
e = arith["e_interval"](M)
r, s = (arith["at_interval"](M, q) for q in (2, 3))
pi = (4 * (r[0] + s[0]), 4 * (r[1] + s[1]))
error = max(e[1] - e[0], pi[1] - pi[0])

def absolute_interval(u):
    a, b, c = u
    er, pr = sorted(b*v for v in e), sorted(c*v for v in pi)
    lo, hi = a*M + er[0] + pr[0], a*M + er[1] + pr[1]
    return max(0, lo, -hi), max(abs(lo), abs(hi))

old_upper = absolute_interval(lin(incumbent, U))[1]
# Any possible improvement must satisfy these bounds, even if the exact
# real optimum is smaller than the lower-degree candidate used at H.
tmax = old_upper + 2 * error * limit
V = [(b, c, M*a + b*e[0] + c*pi[0]) for a,b,c in U]
dual = [cross(V[(j+1)%3], V[(j+2)%3]) for j in range(3)]
assert abs(dot(V[0], dual[0])) == M
bounds = [(limit*(abs(x)+abs(y)) + tmax*abs(z)) // M for x,y,z in dual]
cuboid = math.prod(2*b+1 for b in bounds)
if cuboid > 1000000:
    raise ValueError("rigorous cofactor cover exceeds this replay's budget")

candidates = []
for k in itertools.product(*(range(-j,j+1) for j in bounds)):
    u = lin(k, U)
    if next((a for a in u if a),0) <= 0: # one representative for ±
        continue
    size = max(map(abs,u))
    if size > limit:
        continue
    lo, hi = absolute_interval(u)
    if lo <= old_upper:
        candidates.append((max(H,size),lo,hi,k))
candidates.sort()
records = []
for height, group in itertools.groupby(candidates, key=lambda r:r[0]):
    active = list(group)
    if records:
        active.append(records[-1])
    active.sort(key=lambda r:r[1])
    if len(active) > 1 and active[0][2] >= active[1][1]:
        raise ArithmeticError(f"intervals overlap at a record test (height bit length {height.bit_length()})")
    best = active[0]
    if not records or best[3] != records[-1][3]:
        records.append(best)

if [r[3] for r in records] != [(0,1,0),(1,3,0),(1,4,0)]:
    raise ArithmeticError("unexpected record ladder")
if bounds != [17,25,9] or len(candidates) != 39:
    raise ArithmeticError("unexpected cover or candidate count")

def floor_interval(lo,hi,numerator,denom):
    return [str(lo*numerator//denom),str(arith["ceil"](hi*numerator,denom))]

print(json.dumps({
    "cofactor_bounds": bounds, "covered_integer_tuples":cuboid,
    "candidate_sign_classes":len(candidates),
    "records":[{
        "basis_coordinates":k,
        "activation_height_over_H_times_1e12":floor_interval(height,height,10**12,H),
        "absolute_residual_times_H2_times_1e38":floor_interval(lo,hi,10**38*H**2,M),
        } for height,lo,hi,k in records],
},indent=2))
