#!/usr/bin/env python3
"""Independent exact R239 replay. Run: python3 verify_independent.py < certificate.json"""
import sys, json, itertools, math
from fractions import Fraction
sys.set_int_max_str_digits(0)

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def ceil(a,b): return -((-a)//b)
def lin(k,U): return [sum(k[j]*U[j][i] for j in range(3)) for i in range(3)]
def e_interval(S):
    n,f,a=0,1,1
    while f<=S:
        n+=1
        f*=n
        a=n*a+1
    return S*a//f,ceil(S*((n+1)*a+2),(n+1)*f)
def at_interval(S,q):
    lo=hi=0
    j,t=0,q
    while True:
        v=S//((2*j+1)*t)
        if not v:
            return (lo-1,hi) if j%2 else (lo,hi+1)
        if j%2:
            lo-=v+1
            hi-=v
        else:
            lo+=v
            hi+=v+1
        j+=1
        t*=q*q
def main(c):
    H=(1<<c["heightPowerOfTwo"]) if "heightPowerOfTwo" in c else int(c["H"])
    s=int(c["s"])+64 # independent, finer balanced lattice, not merely a recomputation of its t entries
    M,W=1<< (3*(H-1).bit_length()+s),1<<s
    S=1<<(M.bit_length()+64)
    e=e_interval(S)
    x,y=at_interval(S,2),at_interval(S,3)
    pi=(4*(x[0]+y[0]),4*(x[1]+y[1])) # different Machin splitting
    E,P=((M*(z[0]+z[1])+S)//(2*S) for z in (e,pi))
    for k,z in [(E,e),(P,pi)]:
        assert max(abs(k*S-M*j) for j in z)<S
    def L(u):
        a,b,c=u
        j,k=sorted(b*x for x in e),sorted(c*x for x in pi)
        lo,hi=a*S+j[0]+k[0],a*S+j[1]+k[1]
        return (max(0,lo,-hi),max(abs(lo),abs(hi)))
    U=[[int(x) for x in u] for u in c["U"]]; assert abs(dot(U[0],cross(U[1],U[2])))==1
    A=[lin([int(x) for x in k],U) for k in c["anchorCoordinates"]]
    def sign(u): return next((x>0 for x in u if x),False)
    assert len(A)==2 and A[0]!=A[1] and all(sign(u) and max(map(abs,u))<=H for u in A)
    t=lambda u: dot(u,[M,E,P])
    V=[[W*u[1],W*u[2],t(u)] for u in U]
    den=abs(dot(V[0],cross(V[1],V[2]))); assert den==W*W*M
    upper=max(L(u)[1] for u in A)
    J=W*H
    Wdual=[cross(V[1],V[2]),cross(V[2],V[0]),cross(V[0],V[1])]
    def cover(upper):
        T=upper*M//S+2*H
        lim=[(J*(abs(v[0])+abs(v[1]))+T*abs(v[2]))//den for v in Wdual]
        cuboid=(2*lim[0]+1)*(2*lim[1]+1)*(2*lim[2]+1)
        assert cuboid<=1000000, "coverage too large for this verifier"
        Q=[]
        for k in itertools.product(*(range(-j,j+1) for j in lim)):
            u=lin(k,U)
            if sign(u) and max(map(abs,u))<=H and abs(t(u))<=T:
                a,b=L(u)
                if a<=upper: Q.append((a,b,u))
        return lim,cuboid,sorted(Q)
    lim,cuboid,Q=cover(upper)
    assert len(Q)>=2 and Q[0][1]<Q[1][0] and Q[1][1]<=upper and (len(Q)==2 or Q[1][1]<Q[2][0])
    d=10**40*H**2
    result={"bounds":lim,"cuboid":cuboid,"sign_classes":len(Q),
      "normalized_times_1e40":[[str(a*d//S),str(ceil(b*d,S))] for a,b,u in Q[:2]],
      "triple_prefixes":[[str(x)[:24] for x in u] for a,b,u in Q[:2]]}
    # Certify the exact nearest equality wall, not only the runner-up in absolute value.
    w=Q[0][2]
    def contrasts(u):
        for sig in [-1,1]:
            x=[b-sig*a for a,b in zip(w,u)]
            if x[1] or x[2]:
                g=math.gcd(*x)
                x=[a//g for a in x]
                if not sign(x): x=[-a for a in x]
                lo,hi=L(x);d=abs(x[1])+abs(x[2])
                yield Fraction(lo,d),Fraction(hi,d),x,sig
    possible=list(contrasts(Q[1][2]))
    rho_hi=min(b for a,b,x,sig in possible) # scaled by S
    wall_upper=Q[0][1]+math.ceil(4*H*rho_hi)
    lim2,cuboid2,Q2=cover(wall_upper)
    walls={}
    for _,_,u in Q2:
        if u==w: continue
        for a,b,x,sig in contrasts(u):
            if a<=rho_hi:
                walls[tuple(x)]=(a,b,u,sig)
    sorted_walls=sorted(walls.items(),key=lambda z:z[1][0])
    assert sorted_walls
    x,(lo,hi,u,sig)=sorted_walls[0]
    assert hi<=rho_hi and (len(sorted_walls)==1 or hi<sorted_walls[1][1][0])
    f=Fraction(10**40*H**3,S)
    result["wall"]={"bounds":lim2,"cuboid":cuboid2,"sign_classes":len(Q2),
      "normalized_rho_times_1e40":[str(math.floor(lo*f)),str(math.ceil(hi*f))],
      "from_runner":u==Q[1][2],"representative_sign":sig,
      "contrast_coordinates":[str(v)[:24] for v in x]}
    print(json.dumps(result,indent=2))

if __name__=="__main__": main(json.load(sys.stdin))

