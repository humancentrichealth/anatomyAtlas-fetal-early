# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Confirm signed-grid paths with exact native boundary triangles."""
from collections import defaultdict,deque
from functools import lru_cache
from itertools import product
from math import floor
from topology import decode_geometry
from signed_graph import lattice,STEPS
from specimens import Fetus,cross,minus
import author as a

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def classify_native_shells(path):
    vertices,faces=decode_geometry(a.long_path(path))
    incident=defaultdict(list)
    triangles=[tuple(vertices[i] for i in t) for t in faces]
    for i,t in enumerate(triangles):
        for p in t:incident[p].append(i)
    todo=set(range(len(faces)))
    groups=[]
    while todo:
        frontier=[todo.pop()]; rows=[]
        while frontier:
            i=frontier.pop()
            rows.append(triangles[i])
            for p in triangles[i]:
                for j in incident[p]:
                    if j in todo:todo.remove(j);frontier.append(j)
        volume=sum(dot(x,cross(y,z)) for x,y,z in rows)/6
        groups.append((volume,rows))
    return sorted(groups,key=lambda x:abs(x[0]),reverse=True)

def bins(lo,hi,step):
    return product(*(range(floor(a/step),floor(b/step)+1) for a,b in zip(lo,hi)))

def pierces(p,q,tr):
    o,b,c=tr
    e=minus(b,o); f=minus(c,o); d=minus(q,p)
    h=cross(d,f); det=dot(e,h)
    if abs(det)<1.e-18:return False
    u=dot(minus(p,o),h)/det
    l=cross(minus(p,o),e)
    v=dot(d,l)/det
    t=dot(f,l)/det
    return 1.e-7<t<1-1.e-7 and u>=-1.e-7 and v>=-1.e-7 and u+v<=1+1.e-7

def physically_guarded(field,leaf,seeds):
    """Use positive native nodes and veto shortcuts that pierce a literal triangle."""
    groups=classify_native_shells(leaf)
    principal=next(i for i,(v,_) in enumerate(groups) if v<0)
    donors=[i for i,(v,_) in enumerate(groups) if i!=0 and v>0]
    chosen=[principal,*donors]
    step=.00060
    yz=defaultdict(list)
    tested=[]
    grid=defaultdict(list)
    for i in chosen:
        for tri in groups[i][1]:
            z=tuple(zip(*tri));mins=tuple(map(min,z));maxs=tuple(map(max,z))
            for key in bins(mins[1:],maxs[1:],step):yz[key].append((i,tri))
            entry=len(tested)
            tested.append((tri,mins,maxs))
            for key in bins(mins,maxs,step):grid[key].append(entry)

    @lru_cache(maxsize=30000)
    def rays(y,z):
        y+=1.357e-9;z+=2.131e-9
        key=(floor(y/step),floor(z/step))
        hit=defaultdict(list)
        for i,tri in yz[key]:
            o,b,c=tri
            u=minus(b,o);v=minus(c,o)
            det=u[1]*v[2]-u[2]*v[1]
            if abs(det)<1.e-18:continue
            sy=y-o[1];sz=z-o[2]
            um=(sy*v[2]-sz*v[1])/det
            vm=(u[1]*sz-u[2]*sy)/det
            if um>=0 and vm>=0 and um+vm<=1:
                hit[i].append(o[0]+um*u[0]+vm*v[0])
        return {key:tuple(set(round(x,11) for x in row)) for key,row in hit.items()}

    @lru_cache(maxsize=200000)
    def inside(p):
        x,y,z=coords(p)
        ray=rays(y,z)
        if not (sum(q>x for q in ray.get(principal,()))%2):return False
        return not any(sum(q>x for q in ray.get(i,()))%2 for i in donors)

    def can_step(p,q):
        if min(phi(p),phi(q))>span*3:return True
        f,g=coords(p),coords(q)
        lo=tuple(map(min,zip(f,g)));hi=tuple(map(max,zip(f,g)))
        candidates={t for key in bins(lo,hi,step) for t in grid[key]}
        return not any(pierces(f,g,t) for i in candidates for t,mn,mx in [tested[i]]
                       if all(x<=v and u<=y for x,y,u,v in zip(lo,hi,mn,mx)))

    lk,phi,coords,point=lattice(a.long_path(field))
    span=sum((x-y)**2 for x,y in zip(coords((0,0,0)),coords((1,1,1))))**.5
    locations={k:point(Fetus(14).point(v)) for k,v in seeds.items()}
    start=next(iter(locations.values()))
    q=deque([start]); reached={start:None}; veto=0
    if phi(start)<=0 or not inside(start):q.clear();reached.clear()
    while q:
        p=q.popleft()
        for direction in STEPS:
            t=tuple(x+y for x,y in zip(p,direction))
            if t in reached or not all(0<=i<n for i,n in zip(t,lk)) or phi(t)<=0:continue
            if inside(t) and can_step(p,t):reached[t]=p;q.append(t)
            else:veto+=1
    routes={}
    for k,t in locations.items():
        if t not in reached:continue
        cur=t;points=[]
        while cur is not None:
            points.append(coords(cur));cur=reached[cur]
        routes[k]=points[::-1]
    return {'nativeLeaf':a.pin(leaf),'nativeSdfb':a.pin(field),'nativeShellsSignedCubicMetres':[v for v,_ in groups],
            'principalNegativeShell':principal,'independentlyExcludedPositiveOccupants':donors,'anchorLatticeNodes':locations,
            'positivePhysicalNodes':len(reached),'vetoedNonphysicalLatticeSteps':veto,
            'routesMetres':routes,'reachedTrueExterior':any(any(i in (0,n-1) for i,n in zip(t,lk)) for t in reached)}
