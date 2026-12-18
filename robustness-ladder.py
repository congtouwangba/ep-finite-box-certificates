#!/usr/bin/env python3
"""Exact first-tie radius at every integer height from 2**8192 to 16*2**8192."""
import itertools
import json
import math
import runpy
from fractions import Fraction
from pathlib import Path

root = Path(__file__).resolve().parent
ops = runpy.run_path(str(root/'independent-verifier.py'))
cross, dot, lin = (ops[x] for x in ('cross','dot','lin'))
cert = json.loads((root/'b8192-certificate.json').read_text())
assert cert['heightPowerOfTwo'] == 8192
H = 1 << 8192
M = 1 << 24775
U = [tuple(map(int,row)) for row in cert['U']]
assert abs(dot(U[0], cross(U[1],U[2]))) == 1

e = ops['e_interval'](M)
# Deliberately use Machin's identity, not the other replay's 1/2+1/3 formula.
x,y = (ops['at_interval'](M,k) for k in (5,239))
p = (16*x[0]-4*y[1],16*x[1]-4*y[0])
D = max(e[1]-e[0],p[1]-p[0])
def abs_interval(u):
    a,b,c = u
    ee,pp = sorted(b*t for t in e), sorted(c*t for t in p)
    lo,hi = a*M+ee[0]+pp[0],a*M+ee[1]+pp[1]
    return (max(0,lo,-hi),max(abs(lo),abs(hi)))
def affine(k):
    return lin(k,U)
def height(k):
    return max(map(abs,affine(k)))
def plus(k,w,s):
    return tuple(a+s*b for a,b in zip(k,w))
def canon(k):
    divisor=math.gcd(*k)
    if next(x for x in k if x) < 0:
        divisor=-divisor
    return tuple(x//divisor for x in k)
def slope(u):
    return abs(u[1])+abs(u[2])
def interval(k):
    u=affine(k)
    n=slope(u)
    if n==0:
        return None
    lo,hi=abs_interval(u)
    return Fraction(lo,n),Fraction(hi,n)
V=[(b,c,M*a+e[0]*b+p[0]*c) for a,b,c in U]
cof=[cross(V[(i+1)%3],V[(i+2)%3]) for i in range(3)]
assert abs(dot(V[0],cof[0])) == M
up=lambda f: -((-f.numerator)//f.denominator)
def scaled(lo,hi,denom=1):
    lo,hi=lo/denom,hi/denom
    return [str(lo.numerator//lo.denominator),str(up(hi))]
rows=[]
winners=[(0,1,0),(1,3,0),(1,4,0)]
starts=[H,height(winners[1]),height(winners[2])]
ends=[starts[1]-1,starts[2]-1,16*H]
for start,end,w,seed in zip(starts,ends,winners,[(1,0,0),(0,1,0),(1,3,0)]):
    assert height(seed)<=start and height(w)<=start
    R=min(r[1] for s in (-1,1) if (r:=interval(plus(seed,w,s))) is not None)
    # R is scaled by M, so the cutoff on the integer score is in the same units.
    eta=abs_interval(affine(w))[1]
    limit=eta+up(R*(2*end+slope(affine(w))))+2*D*end
    bounds=[(end*(abs(i)+abs(j))+limit*abs(k))//M for i,j,k in cof]
    cover=math.prod(2*z+1 for z in bounds)
    if cover>1000000:
        raise ArithmeticError('cover exceeds replay budget')
    walls={}
    for k in itertools.product(*(range(-n,n+1) for n in bounds)):
        u=affine(k)
        if k in (w,tuple(-j for j in w)) or not any(k):
            continue
        if next(x for x in u if x)<0 or max(map(abs,u))>end:
            continue
        if abs(dot((M,e[0],p[0]),u))>limit:
            continue
        activation=max(start,max(map(abs,u)))
        for s in (-1,1):
            key=canon(plus(k,w,s))
            if key in walls and walls[key][0]<=activation:
                continue
            r=interval(key)
            if r is not None and r[0]<=R:
                walls[key]=(activation,*r,key,k)
    records=[]
    for active,g in itertools.groupby(sorted(walls.values()),key=lambda t:t[0]):
        cand=list(g)+records[-1:]
        cand.sort(key=lambda t:t[1])
        if len(cand)>1 and cand[0][2]>=cand[1][1]:
            raise ArithmeticError('wall intervals did not separate')
        if not records or records[-1][3]!=cand[0][3]:
            records.append(cand[0])
    assert records and records[0][0]==start
    rows.append(dict(winner=w,cofactor_bounds=bounds,covered_tuples=cover,walls=[
        dict(activation_over_H_times_1e12=scaled(Fraction(t*10**12),Fraction(t*10**12),H),
             radius_times_H3_times_1e12=scaled(lo*H**3*10**12,hi*H**3*10**12,M),
             contrast=k,opponent=v) for t,lo,hi,k,v in records]))
print(json.dumps(rows,indent=2))
