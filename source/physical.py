# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Source-bound fetal lumen topology, stage measurements and tissue registration."""
from collections import defaultdict,deque
from itertools import product
from math import dist
from pathlib import Path
import json
import sys
import author as a
from specimens import Fetus,STAGES,RETURN_YAW,selected_stage_folder
from sections import WHOLE_COMPANIONS
from signed_graph import lattice,STEPS
from topology import decode_geometry,inspect_leaf,sha_mesh,section_contours
from route_geometry import physically_guarded,classify_native_shells,pierces

ANCHORS={
 'ventricle':{'forebrain':(0,53,-2.6),'fourth-ventricle':(0,39,-3.1),'spinal':(0,9,-12.1)},
 'coelom':{'right-perihepatic':(-11,-3,.8),'left-perihepatic':(12,-3,3.0),'caudal-peritoneal':(0,-14,.9)},
 'renal':{'right-medial-renal-pelvis':(-12.13,-10.3,-8.95)},
 'renal-left':{'left-medial-renal-pelvis':(12.13,-9.9,-8.95)},
 'bladder':{'urinary-bladder':(0,-21.5,4.1),'urethral-segment':(0,-27.1,2.43),'rectal-control':(0,-23.1,-7.1)},
 'rectal':{'anorectal-segment':(0,-23.1,-7.1),'distal-anorectal':(0,-27.4,-6.5),'vesical-control':(0,-21.5,4.1)},
 'airway':{'trachea':(0,30,2.2),'left-main-bronchus':(7.9,19,-3.98),'right-main-bronchus':(-7.9,19,-3.98),
           'left-medial-bud':(8.74,14.9,-4.57),'left-lateral-bud':(10.56,14.9,-4.57),
           'right-medial-bud':(-8.74,14.9,-4.57),'right-lateral-bud':(-10.56,14.9,-4.57)},
 'pleura-right':{'right-peripheral-recess':(-14.81,16.6,-5.68)},
 'pleura-left':{'left-peripheral-recess':(14.81,16.6,-5.68)}}

def positive_component(path,keys):
    shape,phi,coords,index=lattice(a.long_path(path))
    loc={k:index(Fetus(14).point(p)) for k,p in keys.items()}
    first=next(iter(loc.values()))
    notes={k:{'nearestGridM':coords(p),'signedMetres':phi(p)} for k,p in loc.items()}
    todo=deque([first]); seen={first:None}; exterior=None
    if phi(first)>0:
        while todo:
            p=todo.popleft()
            if any(x in (0,n-1) for x,n in zip(p,shape)):
                exterior=p
                break
            for move in STEPS:
                q=tuple(x+y for x,y in zip(p,move))
                if q not in seen and all(0<=x<n for x,n in zip(q,shape)) and phi(q)>0:
                    seen[q]=p;todo.append(q)
    for k,p in loc.items():notes[k]['reached']=p in seen and phi(p)>0
    route=[]
    while exterior is not None:
        route.append({'pointMetres':coords(exterior),'signedMetres':phi(exterior)})
        exterior=seen[exterior]
    return {'sdfb':a.pin(path),'effectiveShape':shape,'anchors':notes,
            'boundedPositiveNodes' if not route else 'visitedNodesBeforeExterior':len(seen) if phi(first)>0 else 0,
            'exteriorReached':bool(route),'witnessPathToExterior':route[::-1]}

def centres(points,faces):
    return [tuple(sum(points[i][k] for i in face)/3 for k in range(3)) for face in faces]

def registration(main,loci):
    pts,fs=decode_geometry(a.long_path(main))
    seq=centres(pts,fs)
    sizes=lambda p:[max(x[k] for x in p)-min(x[k] for x in p) for k in range(3)]
    primary_span=dist(sizes(pts),[0,0,0])
    width=2.5e-6
    bucket=lambda p:tuple(int(x//width) for x in p)
    cache=defaultdict(list)
    for point in seq:cache[bucket(point)].append(point)
    near=list(product((-1,0,1),repeat=3))
    result={}
    for role,p in loci.items():
        points,faces=decode_geometry(a.long_path(p))
        eps=(primary_span+dist(sizes(points),[0,0,0]))/65535+.18e-6
        maximum=0.
        mismatch=0
        for q in centres(points,faces):
            b=bucket(q)
            amount=min((dist(q,r) for offset in near for r in cache.get(tuple(x+y for x,y in zip(b,offset)),())),default=1.)
            maximum=max(maximum,amount)
            mismatch+=amount>eps
        result[role]={'registeredLeaf':a.pin(p),'actualTriangles':len(faces),'availableNativePrimaryTriangleCentroids':len(fs),
                      'maximumCentroidDifferenceMetres':maximum,'combinedQuantizationMetres':eps,'outsideEncodingWitness':mismatch}
    return result

def metrology(age,folder,leaf):
    def source(key):return folder/'components'/(key+'.10d')
    bodily,_=decode_geometry(source('body-wall'))
    bowel,_=decode_geometry(source('rotating-midgut-loop'))
    gate=Fetus(age).point((0,-13,17.5))[2]
    left_kidney,_=decode_geometry(source('left-kidney'))
    gland,_=decode_geometry(source('left-suprarenal-cortex'))
    bowel_span=[min(x[2] for x in bowel),max(x[2] for x in bowel)]
    centre_limit=Fetus(age).point((6.,0,0))[0]
    axial_bodily=[q for q in bodily if abs(q[0])<centre_limit]
    apex=max(q[1] for q in axial_bodily); rump=min(q[1] for q in axial_bodily)
    surface=(max(x[2] for x in bodily if abs(x[0])<.003 and
        abs(x[1]-Fetus(age).point((0,-13,0))[1])<.002))
    wall=source('peritoneal-boundary')
    shell=next(t for sign,t in classify_native_shells(wall) if sign<0)
    # Examine the actual bowel wall vertex farthest into the cord direction.
    farthest=max(bowel,key=lambda p:p[2])
    p=(farthest[0],farthest[1]+1.13e-9,farthest[2]+2.07e-9)
    tests=sum(pierces(p,(.180,p[1],p[2]),tri) for tri in shell)
    return {'gaClinicalLmpWeeks':age,'approximatePostfertilizationWeeks':age-2,'source':a.pin(leaf),
       'nativeInlineMeshSha256':sha_mesh(a.long_path(leaf)),'modeledCrownRumpProjectionMillimetres':1000*(apex-rump),
       'umbilicalAnteriorDatumMetres':gate,'midgutMaxAnteriorMetres':bowel_span[1],
       'midgutNativeVerticesAnteriorOfDatum':sum(q[2]>gate for q in bowel),
       'outerBowelVertexFarthestAnteriorMetres':farthest,
       'sameStagePeritonealBoundary':a.pin(wall),
       'farthestBowelPointWithinHerniatedOrAbdominalSerosalEnvelope':bool(tests%2),
       'terminalVentralEnvelopeAtRingMetres':surface,
       'leftRenalUpperPoleToSuprarenalInferiorYGapMetres':min(q[1] for q in gland)-max(q[1] for q in left_kidney),
       'allometryStatus':'Representative chart dimensions, cross-sectional specimens, no clinical gestational age estimator.',
       'umbilicalDatumMeaning':'Unherniated anterior abdominal wall reference carried by each stage scale. Bowel position and the living lining remain separate native compartments.',
       'physiologicalHerniationVisible':age<=11,'authoredMesentericAxisBowelReorientationRadians':RETURN_YAW[age],
       'rotationScope':'Local loop orientation through modeled return. This is a representative axial pose change, not a claim of a single specimen rigid rotation.'}

def run(mounted,cut,variant,filename='native-anatomical-route-and-stage-metrology.json'):
    main=a.HERE/mounted/'export'/(a.SLUG+'.10d')
    reg=json.loads((a.HERE/cut/'descriptor-registration.json').read_bytes())['sections']
    fields={r['key']:Path(r['sourceField']['path']) for r in reg.values() if r['key']!='whole'}
    leaves={r['key']:Path(r['sourceLeaf']['path']) for r in reg.values() if r['key']!='whole'}
    routes={key:positive_component(field,ANCHORS[key]) for key,field in fields.items()}
    for key,r in routes.items():
        print(key,r['exteriorReached'],[(n,round(v['signedMetres']*1000,4),v['reached']) for n,v in r['anchors'].items()],flush=True)
    guarded={key:physically_guarded(fields[key],leaves[key],ANCHORS[key]) for key in ('coelom','airway')}
    for key,report in guarded.items():
        assert set(report['routesMetres'])==set(ANCHORS[key]) and not report['reachedTrueExterior'],(key,report)
        print('native triangle-gated route',key,report['positivePhysicalNodes'],report['vetoedNonphysicalLatticeSteps'],flush=True)
    for key in ('ventricle','renal','renal-left','bladder','rectal','pleura-right','pleura-left'):
        assert not routes[key]['exteriorReached'] and routes[key]['boundedPositiveNodes']>0,(key,routes[key])
    stage_data=[]
    for ga in STAGES:
        p=a.HERE/(mounted if ga==14 else selected_stage_folder(ga,variant))/'export'
        leaf=main if ga==14 else p/f'GA{ga:02d}.10d'
        stage_data.append(metrology(ga,p,leaf))
    mapping=registration(main,leaves)
    for key,r in mapping.items():print(key,r['outsideEncodingWitness'],r['maximumCentroidDifferenceMetres'],flush=True)
    names=('fetal-liver','right-kidney','left-kidney','right-suprarenal-cortex','left-suprarenal-cortex')
    key='oblique-coronal-liver-bilateral-adrenals-and-upper-renal-poles'
    plane=WHOLE_COMPANIONS[key]
    visual={}
    for name in names:
        p=main.parent/'components'/(name+'.10d')
        outlines=section_contours(decode_geometry(p),plane)
        tissue=sum(x['areaM2'] for x in outlines if not x['enclosedPositiveContour'])
        assert tissue>1.e-6,(name,plane,outlines)
        visual[name]={'source':a.pin(p),'trueInPlaneTissueAreaSquareMm':tissue*1.e6,'exactNativeCrossContours':outlines}
    a.save(a.HERE/cut/filename,{'primary':a.pin(main),
       'nativePrimaryTopology':inspect_leaf(a.long_path(main)),
       'locallySampledPositiveRoutes':routes,'exactNativeTriangleGuardedRoutes':guarded,
       'obliqueHepatorenalPlane':{'name':key,'exactPlaneABCD':plane,'comparedNativeConstituents':visual},
       'stageMeasurements':stage_data,'sameCoordinateRegistration':mapping})

if __name__=='__main__':run(*sys.argv[1:])
