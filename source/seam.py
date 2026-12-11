# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native registered body-wall ports adapted from Wave 83 CS19–23."""
from math import dist
import author as a

def linked_body(fetus,primary,ports):
    rows=fetus.rows
    n=len(primary[0])
    pieces=[]
    seams={}
    def emit(key,grid,weld=False,ruled=False):
        native=[[tuple(round(v,9) for v in fetus.point(p)) for p in ring] for ring in grid]
        name='surface_'+key
        if weld:
            rows.append(a.loft(name+'_working',[[tuple(v*256 for v in p) for p in ring] for ring in native],
                               False,1,'linear'))
            rows.append(a.inv(name,'manifold.realize_instances',
                           '{instances:{prototype:'+name+'_working,points:[[0,0,0]]}}'))
        else:
            rows.append(a.loft(name,native,False,1 if ruled else 2,'linear' if ruled else 'cubic'))
        pieces.append((name,weld))

    def apex(ring,other,span):
        home=tuple(sum(p[i] for p in ring)/len(ring) for i in range(3))
        next_=tuple(sum(p[i] for p in other)/len(other) for i in range(3))
        d=dist(home,next_)
        return [tuple(x+span*(x-y)/d for x,y in zip(home,next_))]*len(ring)

    emit('caudal',[apex(primary[0],primary[1],.21),primary[0]],True)
    emit('cranial',[primary[-1],apex(primary[-1],primary[-2],.20)],True)
    cursor=0
    for level,ports_at_level in sorted(ports.items()):
        if level>cursor:
            emit(f'main_{level}',primary[cursor:level+1])
        lower,upper=primary[level:level+2]
        ordered=sorted((start%n,key,length,rings) for key,start,length,rings in ports_at_level)
        for i,(start,key,length,extension) in enumerate(ordered):
            indices=[k%n for k in range(start,start+length+1)]
            border=[upper[k] for k in indices]+[lower[k] for k in reversed(indices)]
            proximal=extension[-1]
            best=min(range(len(border)),key=lambda offset:sum(dist(u,v)**2 for u,v in zip(proximal,border[offset:]+border[:offset])))
            border=border[best:]+border[:best]
            side=-1 if key.startswith('right') else 1
            def shoulder(fraction,lift):
                return [((1-fraction)*p[0]+fraction*q[0]+side*lift,
                         (1-fraction)*p[1]+fraction*q[1],
                         (1-fraction)*p[2]+fraction*q[2]) for p,q in zip(border,proximal)]
            if fetus.ga<=13 and key.endswith('arm'):
                emit(key+'_collar',[*extension,shoulder(.56,.16),shoulder(.23,.29),border],ruled=True)
            else:
                emit(key+'_collar',[*extension,shoulder(.54,.98),shoulder(.20,1.03),border])
            emit(key+'_distal',[apex(extension[0],extension[1],.36),extension[0]],True)
            seams[key]=border
            finish=start+length
            next_start=ordered[(i+1)%len(ordered)][0]+(n if i==len(ordered)-1 else 0)
            lows=[lower[k%n] for k in range(finish,next_start+1)]
            ups=[upper[k%n] for k in range(finish,next_start+1)]
            emit(key+'_body_band',[[lows[0],*lows,lows[-1],lows[0]],
                                      [lows[0],*ups,lows[-1],lows[0]]],True)
        cursor=level+1
    if cursor<len(primary)-1:
        emit('main_cranial',primary[cursor:])
    components=[]
    for name,weld in pieces:
        rescale=',scale:[0.00390625,0.00390625,0.00390625]' if weld else ''
        components.append('{key:"'+name+'",mesh:'+name+rescale+'}')
    rows.append(a.inv('outer_integrated_body','manifold.sweep_assembly_profile',
       '{title:"continuous fetal skin with shared shoulder and hip port rims",parts:['+','.join(components)+']}'))
    return 'outer_integrated_body.mesh',seams
