# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Decode exact native staged solids and classify proper-crossing owners."""
from collections import Counter
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from bisect import bisect_right
import sys
import author as a
from specimens import Fetus
from crossings import surface_pair_screen
from topology import inspect_leaf,decode_geometry,sha_mesh

def scan(root,age):
    path=root/'export'/f'GA{age:02d}.10d'
    whole=inspect_leaf(path)
    points,faces=decode_geometry(path)
    cohort=Fetus(age).build()
    starts=[]; owners=[]; cursor=0; native_defects={}
    for key in cohort.parts:
        comp=root/'export'/'components'/(key.replace('_','-')+'.10d')
        shape=inspect_leaf(comp)
        starts.append(cursor); owners.append(key)
        cursor+=shape['meshTriangles']
        if shape['boundaryEdges'] or shape['unbalancedEdges'] or shape['nonmanifoldEdges']:
            native_defects[key]=[shape['boundaryEdges'],shape['unbalancedEdges'],shape['nonmanifoldEdges']]
    assert cursor==len(faces)
    review=surface_pair_screen(points,faces,100000)
    counts=Counter(); examples={}
    for found in review.pop('firstCrossings'):
        hit=tuple(owners[bisect_right(starts,i)-1] for i in found['triangles'])
        counts[hit]+=1
        if hit not in examples:examples[hit]=found
    print(root.name,whole['meshTriangles'],whole['boundaryEdges'],whole['unbalancedEdges'],review,counts.most_common(),flush=True)
    a.save(root/'native-topology-probe.json',{'source':a.pin(path),'nativeMeshSha256':sha_mesh(path),
        'nativeMeshTopology':whole,'properCrossings':review,
        'componentNativeDefects':native_defects,
        'crossingCohorts':[{'owners':pair,'count':n,'example':examples[pair]} for pair,n in counts.most_common()]})

if __name__=='__main__':scan(a.HERE/sys.argv[1],int(sys.argv[2]))
