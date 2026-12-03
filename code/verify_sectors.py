"""Standalone rational verification of the exported planar covering proof."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json

SCALE=10**6
RADIUS=525720


def require(condition):
    if not condition:
        raise ValueError("Invalid covering certificate")


def sqrt_ceil(n):
    t=isqrt(n)
    return t+int(t*t!=n)


def cut(polygon, a,b,c):
    """Exact Sutherland-Hodgman clipping, including degenerate polygons."""
    if not polygon:
        return []
    out=[]
    p=polygon[-1]
    hp=a*p[0]+b*p[1]-c
    for q in polygon:
        hq=a*q[0]+b*q[1]-c
        if (hp<0<hq) or (hq<0<hp):
            t=Q(hp,hp-hq)
            out.append((p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])))
        if hq<=0:
            out.append(q)
        p,hp=q,hq
    return out


def initial(l,u,normals):
    # Recover independent rational support bounds in scaled coordinates.
    am=Q(SCALE*SCALE,2*u)-u
    ap=Q(SCALE*SCALE,2*l)-l
    def bsquare(k):
        return SCALE**2-Q(SCALE**4,4*k*k)
    bl,bu=bsquare(l),bsquare(u)
    bm=isqrt(bl.numerator//bl.denominator)
    bp=isqrt(bu.numerator//bu.denominator)+1
    require(0<bm and bm**2<=bl<=bu<=bp**2 and 0<am<=ap)
    poly=[(-u,0),(u,0),(u,u),(-u,u)]
    poly=cut(poly,-bm,-ap,0)
    for nx,ny in normals:
        norm=nx**2+ny**2
        cap1=sqrt_ceil(u*u*norm)
        cap2=(max(nx*am,nx*ap)+max(-ny*bm,-ny*bp)
              +sqrt_ceil(SCALE*SCALE*norm))
        poly=cut(poly,nx,ny,min(cap1,cap2))
    return [poly,[(x,-y) for x,y in poly]]


def replay(parts,rows,counts):
    kind,*data=next(rows)
    counts[kind]+=1
    if kind=="D":
        x,y=data
        for poly in parts:
            for u,v in poly:
                require((u-x)**2+(v-y)**2<=RADIUS**2)
        return
    if kind=="E":
        require(not any(parts))
        return
    require(kind=="C")
    a,b,top,second=data
    require(a*a+b*b>0 and top+second>=0)
    require((top+second)**2>=SCALE*SCALE*(a*a+b*b))
    replay([cut(p,a,b,top) for p in parts],rows,counts)
    replay([cut(p,-a,-b,second) for p in parts],rows,counts)


def algebra():
    g=lambda x:5*x**4-5*x*x+1
    lo,r,cutoff=Q(524,1000),Q(526,1000),Q(5257,10000)
    require(g(cutoff)>0 and g(Q(RADIUS,SCALE))>0 and g(r)<0 and r*r<Q(1,2))
    require(cutoff**2-Q(1,4)>Q(16,100)**2)
    require((r*r-cutoff**2)/(2*Q(16,100))<Q(1,1000))
    require(cutoff-Q(1,1000)>lo)
    require(Q(16,100)/(r+Q(16,100))>Q(23,100))
    require(lo**4*(4*lo*lo-1)>Q(9,10)**2*r**4*(4*r*r-1))
    require(5*Q(23,100)*Q(9,10)>1)


def negative_controls(proof):
    l,u,n,records=proof["intervals"][0]
    polys=initial(l,u,proof["normals"][str(n)])
    for kind in ("D","C"):
        altered=[row.copy() for row in records]
        row=next(row for row in altered if row[0]==kind)
        if kind=="D":
            row[1]=10*SCALE
        else:
            row[3]=row[4]=0
        try:
            replay(polys,iter(altered),dict(D=0,C=0,E=0))
        except ValueError:
            continue
        raise RuntimeError(f"Accepted a corrupted {kind} record")


def main():
    algebra()
    proof=json.loads(Path(__file__).with_name("sector_proof.json").read_text())
    right=526000
    counts=dict(D=0,C=0,E=0)
    for l,u,n,records in proof["intervals"]:
        require(l==right and l<u and u<=577351)
        parts=initial(l,u,proof["normals"][str(n)])
        rows=iter(records)
        replay(parts,rows,counts)
        require(next(rows,None) is None)
        right=u
    require(right==577351 and 3*right**2>=SCALE**2)
    negative_controls(proof)
    print("Rejected a displaced leaf disk and a collapsed fork width.")
    print("Analytic endpoint inequalities verified with rational arithmetic.")
    print(f"{len(proof['intervals'])} contiguous closed intervals from .526 to {right/SCALE:.6f}.")
    print(f"{counts['C']} width splits and {counts['D']} disk leaves independently verified.")
    print("Exact rational clipping throughout. No trigonometry, floating point, or generator import.")


if __name__=="__main__":
    main()
