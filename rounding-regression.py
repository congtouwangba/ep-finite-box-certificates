#!/usr/bin/env python3
"""Replay the exact nearest-dyadic precision ladder for the public H=2^8192 box."""
import itertools
import json
import math
import runpy
import sys
from pathlib import Path

sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
arithmetic = runpy.run_path(str(HERE / "independent-verifier.py"))
cross, dot, lin = (arithmetic[k] for k in ("cross", "dot", "lin"))
cert = json.loads((HERE / "b8192-certificate.json").read_text())
if cert["heightPowerOfTwo"] != 8192:
    raise ValueError("expected the H=2^8192 certificate")
H = 1 << cert["heightPowerOfTwo"]
U = [[int(x) for x in u] for u in cert["U"]]
winner, runner = (tuple(map(int, k)) for k in cert["anchorCoordinates"])
assert abs(dot(U[0], cross(U[1], U[2]))) == 1
S = 1 << (24577 + 64)
e = arithmetic["e_interval"](S)
x, y = (arithmetic["at_interval"](S, q) for q in (2, 3))
pi = (4 * (x[0] + y[0]), 4 * (x[1] + y[1])) # arctan(1/2)+arctan(1/3)=pi/4

def nearest(iv, M):
    lo, hi = ((2 * M * z + S) // (2 * S) for z in iv)
    if lo != hi:
        raise ArithmeticError("directed bounds did not resolve rounding")
    return lo

def solve(p):
    M = 1 << p
    E, P = (nearest(iv, M) for iv in (e, pi))
    def score(u):
        return dot(u, (M, E, P))
    tmax = abs(score(lin(winner, U))) # valid incumbent
    V = [(u[1], u[2], score(u)) for u in U]
    dual = [cross(V[(j + 1) % 3], V[(j + 2) % 3]) for j in range(3)]
    assert abs(dot(V[0], dual[0])) == M
    lim = tuple((H * (abs(x) + abs(y)) + tmax * abs(z)) // M for x, y, z in dual)
    if math.prod(2 * j + 1 for j in lim) > 10000:
        raise ValueError("cofactor cover exceeds the replay budget")
    best, keys = tmax, []
    for k in itertools.product(*(range(-j, j + 1) for j in lim)):
        u = lin(k, U)
        if next((a for a in u if a), 0) <= 0 or max(map(abs, u)) > H:
            continue
        t = abs(score(u))
        if t < best:
            best, keys = t, [k]
        elif t == best:
            keys.append(k)
    return lim, keys

expected = [
    ((18, 1, 2), [winner]),
    ((14, 2, 1), [runner]),
    ((3, 1, 0), [(1, -1, 0)]),
    ((2, 1, 0), [winner]),
    ((1, 1, 0), [winner]),
    ((1, 1, 0), [winner]),
]
for p, want in zip(range(24572, 24578), expected):
    got = solve(p)
    if got != want:
        raise ArithmeticError(f"{p} bits: got {got}, expected {want}")
    lim, keys = got
    name = "winner" if keys == [winner] else "runner-up" if keys == [runner] else "third vector"
    print(f"{p} bits: {name}, cover={lim}, unique basis coordinates={keys[0]}")
