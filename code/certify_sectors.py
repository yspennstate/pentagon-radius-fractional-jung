"""Exact enclosing-disk certificate for diameter-one planar data.

Integer polygons enclose two retained sectors. A successful leaf checks
every vertex against an integer-centered disk. At a fork the retained
data lie on one side of at least one of two rational cuts by diameter.
Float arithmetic suggests directions and disk centers only.
"""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
from itertools import combinations
from math import ceil, cos, hypot, isqrt, pi, sin
from random import Random

S = 1_000_000
TARGET = 525_720
START = 526_000
JUNG_UP = isqrt((S*S)//3) + 1


def ceildiv(a,b):
    return -((-a)//b)


def rootup(a):
    r=isqrt(a)
    return r+(r*r<a)


def cross(o,p,q):
    return (p[0]-o[0])*(q[1]-o[1])-(p[1]-o[1])*(q[0]-o[0])


def hull(points):
    pts=sorted(set(points))
    if len(pts)<3:
        return pts
    def chain(seq):
        out=[]
        for p in seq:
            while len(out)>1 and cross(out[-2],out[-1],p)<=0:
                out.pop()
            out.append(p)
        return out
    return chain(pts)[:-1]+chain(reversed(pts))[:-1]


def clip(poly, a,b,d):
    """Outer grid polygon for intersection with ax+by <= d."""
    if not poly:
        return []
    vals=[a*x+b*y-d for x,y in poly]
    if max(vals)<=0:
        return poly
    if min(vals)>0:
        return []
    result=[]
    for j,((x,y),v) in enumerate(zip(poly,vals)):
        if v<=0:
            result.append((x,y))
        z=vals[j-1]
        if v*z<0:
            u,w=poly[j-1]
            den=abs(z-v)
            xx,yy=u*abs(v)+x*abs(z),w*abs(v)+y*abs(z)
            for i in {xx//den,ceildiv(xx,den)}:
                for k in {yy//den,ceildiv(yy,den)}:
                    result.append((i,k))
    return hull(result)


def directions(count):
    return [(round(100000*cos(2*pi*i/count)), round(100000*sin(2*pi*i/count)))
            for i in range(count)]


def outer(lo,hi,count):
    # a/S = 1/(2R)-R, b/S = sqrt(1 - 1/(4R^2)) in real units.
    amin=S*S//(2*hi)-hi
    amax=ceildiv(S*S,2*lo)-lo
    def bfloor(r):
        return isqrt((4*r*r-S*S)*S*S//(4*r*r))
    bmin=bfloor(lo)
    bmax=bfloor(hi)+1
    p=[(-hi,0),(hi,0),(hi,hi),(-hi,hi)]
    p=clip(p,-bmin,-amax,0)
    for nx,ny in directions(count):
        norm=nx*nx+ny*ny
        off=max(nx*amin,nx*amax)+max(-ny*bmin,-ny*bmax)
        p=clip(p,nx,ny,min(rootup(hi*hi*norm),off+rootup(S*S*norm)))
    return p,[(x,-y) for x,y in reversed(p)]


def distance2(p,q):
    return (p[0]-q[0])**2+(p[1]-q[1])**2


def support_disk(points):
    # Incremental minimum disk used only as a heuristic. Every proposed
    # disk passes a separate exact check before the leaf is accepted.
    points=sorted(set(points))
    Random(41).shuffle(points)
    center=(0,0)
    radius=-1
    support=[]
    for i,p in enumerate(points):
        if distance2(center,p)<=radius+0.0001:
            continue
        center,radius,support=p,0,[p]
        for j in range(i):
            q=points[j]
            if distance2(center,q)<=radius+0.0001:
                continue
            center=((p[0]+q[0])/2,(p[1]+q[1])/2)
            radius=distance2(center,p)
            support=[p,q]
            for k in range(j):
                t=points[k]
                if distance2(center,t)<=radius+0.0001:
                    continue
                u,v=q[0]-p[0],q[1]-p[1]
                x,y=t[0]-p[0],t[1]-p[1]
                det=2*(u*y-v*x)
                if not det:
                    continue
                s1,s2=u*u+v*v,x*x+y*y
                center=(p[0]+(s1*y-v*s2)/det,p[1]+(u*s2-s1*x)/det)
                radius=distance2(center,p)
                support=[p,q,t]
    return tuple(round(c) for c in center),support


def covers(parts,stats,tree,depth=0):
    pts=[p for poly in parts for p in poly]
    if not pts:
        tree.append(["E"])
        stats["empty"]+=1
        return True
    center,support=support_disk(pts)
    if max(distance2(center,p) for p in pts)<=TARGET*TARGET:
        tree.append(["D",*center])
        stats["disk"]+=1
        stats["depth"]=max(stats["depth"],depth)
        return True
    if len(support)<2 or depth>=32:
        return False
    p,q=max(combinations(support,2),key=lambda pair:distance2(*pair))
    if distance2(p,q)<=S*S:
        return False
    a,b=q[0]-p[0],q[1]-p[1]
    mid=a*(p[0]+q[0])+b*(p[1]+q[1])
    width=rootup(S*S*(a*a+b*b))
    # If points violate both half-planes, their projected difference
    # exceeds S*||(a,b)||. All admissible data obey at least one cut.
    cuts=((a,b,ceildiv(mid+width,2)),(-a,-b,ceildiv(-mid+width,2)))
    tree.append(["C",a,b,cuts[0][2],cuts[1][2]])
    stats["fork"]+=1
    for u,v,d in cuts:
        child=[clip(poly,u,v,d) for poly in parts]
        if child==list(parts) or not covers(child,stats,tree,depth+1):
            return False
    return True


def certify(lo,hi,stats,packet,directions=80):
    trial=Counter()
    tree=[]
    if covers(outer(lo,hi,directions),trial,tree):
        packet.append([lo,hi,directions,tree])
        stats["intervals"]+=1
        stats["max_depth"]=max(stats["max_depth"],trial["depth"])
        for name in ("empty","disk","fork"):
            stats[name]+=trial[name]
        return
    if hi-lo<=1:
        if directions<1280:
            return certify(lo,hi,stats,packet,2*directions)
        raise ArithmeticError(f"Uncertified interval [{lo},{hi}]/{S}")
    mid=(lo+hi)//2
    certify(lo,mid,stats,packet,directions)
    certify(mid,hi,stats,packet,directions)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--lo",type=int,default=START)
    parser.add_argument("--hi",type=int,default=JUNG_UP)
    parser.add_argument("--target",type=int,default=TARGET)
    parser.add_argument("--save",type=Path)
    args=parser.parse_args()
    TARGET=args.target
    stats=Counter()
    packet=[]
    certify(args.lo,args.hi,stats,packet)
    if args.save:
        normals={n:directions(n) for n in sorted({row[2] for row in packet})}
        args.save.write_text(json.dumps(dict(intervals=packet,normals=normals),separators=(",",":"))+"\n")
    assert stats["fork"]+stats["intervals"]==stats["disk"]+stats["empty"]
    print(f"target {TARGET}/{S}, closed R interval [{args.lo}, {args.hi}]/{S}")
    print(dict(sorted(stats.items())))
    print("All leaves passed exact squared-distance or emptiness tests.")
