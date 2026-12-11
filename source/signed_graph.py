# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from collections import deque
from struct import unpack_from,pack,unpack
from itertools import product
from functools import lru_cache
import author as a

def lattice(path):
    raw=path.read_bytes()
    assert raw[:4]==b'SDFB'
    count=unpack_from('<I',raw,8)[0]; origin=unpack_from('<3f',raw,12); spacing=unpack_from('<3f',raw,24)
    scale=unpack_from('<f',raw,36)[0]; n=unpack_from('<3I',raw,40)
    stride=(len(raw)-64)//count; bricks={}
    for offset in range(64,len(raw),stride):
        x,y,z,k=unpack_from('<IIIB',raw,offset)
        bricks[k,x,y,z]=offset
    top=max(k[0] for k in bricks);shape=tuple((v*8-1)*2**top+1 for v in n)
    h=tuple(d/2**top for d in spacing)
    @lru_cache(maxsize=250000)
    def signed(p,level=top):
        x,y,z=p
        o=bricks.get((level,x//8,y//8,z//8))
        if o is not None:
            i=x%8+8*(y%8)+64*(z%8)
            value=unpack_from('<h',raw,o+64+2*i)[0]
            if value:return unpack('<f',pack('<f',value*scale))[0]
            return -scale/4 if raw[o+1088+i//8] & 1<<(i%8) else scale/4
        if not level:return 32767*scale
        axes=[[(v//2,1.)] if not v%2 else [(v//2,.5),(v//2+1,.5)] for v in p]
        return sum(wx*wy*wz*signed((i,j,k),level-1) for (i,wx),(j,wy),(k,wz) in product(*axes))
    def coords(p):
        return tuple(x+y*z for x,y,z in zip(origin,p,h))
    def quant(point):
        return tuple(max(0,min(n-1,round((p-o)/d))) for p,o,d,n in zip(point,origin,h,shape))
    return shape,signed,coords,quant

STEPS=tuple(tuple(s*v for v in offset) for offset in product((0,1),repeat=3) if any(offset) for s in (-1,1))

def flood(field,anchors,mode):
    shape,phi,geometry,idx=lattice(field)
    choices=[idx(x) for x in anchors]
    seeds=[p for p in choices if phi(p)>0]
    assert seeds, (anchors,[(p,phi(p)) for p in choices],field)
    q=deque([seeds[0]]); visited={seeds[0]:None}; endpoint=None
    while q:
        p=q.popleft()
        if any(x==0 or x==n-1 for x,n in zip(p,shape)):
            endpoint=p
            break
        for shift in STEPS:
            step=tuple(x+y for x,y in zip(p,shift))
            if step not in visited and all(0<=x<n for x,n in zip(step,shape)) and phi(step)>0:
                q.append(step);visited[step]=p
    ray=[]
    if endpoint is not None:
        step=endpoint
        while step is not None:
            ray.append(step)
            step=visited[step]
    return {'role':mode,'field':a.pin(field),'effectiveShape':shape,'anchor':geometry(seeds[0]),'anchorPhiM':phi(seeds[0]),
            'positiveVisitedNodes':len(visited),'boundaryReached':endpoint is not None,
            'boundaryWitnessMetres':[geometry(x) for x in ray[::-1]],
            'boundaryWitnessSignsM':[phi(x) for x in ray[::-1]]}

