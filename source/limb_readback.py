# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Prove exact opposing native faces along all four gestational skin-root rims."""
from collections import defaultdict
from itertools import product
from math import dist,floor
import json
from pathlib import Path
import sys
import author as a
from specimens import Fetus,STAGES,selected_stage_folder
from topology import decode_geometry
from route_geometry import classify_native_shells

def inspect(age,folder,previous):
    body=folder/'components/body-wall.10d'
    f=Fetus(age)
    f.body()
    points,tris=decode_geometry(body)
    edge_faces=defaultdict(list)
    for idx,face in enumerate(tris):
        for i,j in zip(face,face[1:]+face[:1]):
            u,v=points[i],points[j]
            edge_faces[tuple(sorted((u,v)))].append((idx,u,v))
    extent=dist([max(v[i] for v in points)-min(v[i] for v in points) for i in range(3)],[0,0,0])
    tolerance=extent/65535+.000000175
    bin_id=lambda p:tuple(floor(c/tolerance) for c in p)
    clouds=defaultdict(set)
    for p in points:clouds[bin_id(p)].add(p)
    near=list(product((-1,0,1),repeat=3))
    exact={}
    for name,rim in sorted(f.limb_port_seams.items()):
        projected=[f.point(p) for p in rim]
        found=[]
        for p in projected:
            b=bin_id(p)
            q=min((q for off in near for q in clouds.get(tuple(x+y for x,y in zip(b,off)),())),
                  key=lambda q:dist(p,q),default=None)
            assert q is not None and dist(p,q)<=tolerance,(age,name,p)
            found.append(q)
        faces=[]
        for u,v in zip(found,found[1:]+found[:1]):
            owner=edge_faces[tuple(sorted((u,v)))]
            assert len(owner)==2 and owner[0][1:]==owner[1][1:][::-1],(age,name,u,v,owner)
            faces.append([owner[0][0],owner[1][0]])
        exact[name]={'pairedDirectedEdges':len(faces),'nativePairedIncidentFaceIds':faces,
                     'exactDecodedSharedRimMetres':found,'maximumRimQuantizationDifferenceMetres':max(map(dist,found,projected))}
    signed=classify_native_shells(body)
    assert len(signed)==2 and sum(v>0 for v,_ in signed)==1,(age,[(v,len(t)) for v,t in signed])
    bones={}
    for path in sorted((folder/'components').glob('*center.10d')):
        old=previous/'components'/path.name
        assert a.pin(path)['sha256']==a.pin(old)['sha256'],(age,path.name)
        bones[path.stem]=a.pin(path)
    opened=folder/'views/opened-outer-wall-viscera.10d'
    return {'stage':age,'nativeSkinWithPortConnections':a.pin(body),'rimQuantizationToleranceMetres':tolerance,
            'signedBodyShells':[{'signedCubicMetres':v,'triangles':len(t)} for v,t in signed],
            'seams':exact,'coordinateIdenticalRetainedOssificationCentres':bones,
            'openedViewSameRegistration':a.pin(opened),'openedViewNativePlaneABCD':[0,0,1,.002867]}

def main(tag,mounted):
    stages={}
    for age in STAGES:
        previous='k' if age in (9,15,16) else 'j'
        baseline=a.HERE/('selected-field-j' if age==14 else f'stage-GA{age:02d}-{previous}')/'export'
        folder=a.HERE/(mounted if age==14 else selected_stage_folder(age,tag))/'export'
        stages[age]=inspect(age,folder,baseline)
        print(age,len(stages[age]['seams']),flush=True)
    a.save(a.HERE/mounted/'native-four-joint-seam-readback.json',{'stages':stages})

if __name__=='__main__':main(*sys.argv[1:])
