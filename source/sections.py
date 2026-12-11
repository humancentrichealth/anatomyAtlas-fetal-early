# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Bind every developmental cut to the same native staged source coordinates."""
from concurrent.futures import ThreadPoolExecutor
from subprocess import run
import json
import sys
import author as a
from specimens import PLANES

WHOLE_COMPANIONS={
 'oblique-coronal-liver-bilateral-adrenals-and-upper-renal-poles':[0,-.688749461914693,.7249994335944138,.0036249971679720686],
 'anterior-offset-coronal-fetal-liver':[0,0,1,-.003]}

LOCALS={
 'axial-intracerebral-fetal-ventricles':('ventricle',[0,1,0,-.04558]),
 'axial-hepatointestinal-peritoneal-compartment':('coelom',[0,1,0,.00258]),
 'right-coronal-metanephric-pelvicalyceal':('renal',[0,0,1,.007697]),
 'left-coronal-metanephric-pelvicalyceal':('renal-left',[0,0,1,.007697]),
 'sagittal-postpartition-bladder-and-urethra':('bladder',[1,0,0,0]),
 'sagittal-postpartition-anorectal-route':('rectal',[1,0,0,0]),
 'axial-pseudoglandular-tracheal-lumen':('airway',[0,1,0,-.02365]),
 'sagittal-pseudoglandular-tracheal-and-carinal-lumen':('airway',[1,0,0,0]),
 'axial-right-pleural-recess':('pleura-right',[0,1,0,-.014276]),
 'axial-left-pleural-recess':('pleura-left',[0,1,0,-.014276]),
}

def prepare(tag,mounted,variant):
    base=a.HERE/tag
    leaf=a.HERE/mounted/'export'/(a.SLUG+'.10d')
    items=[(name,'whole',plane,leaf) for name,plane in {**PLANES,**WHOLE_COMPANIONS}.items()] if a.long_path(leaf).is_file() else []
    refinements={'airway':variant,'bladder':'h','ventricle':'h'}
    items += [(name,key,plane,a.HERE/f'local-{key}-{refinements.get(key,"f")}'/'export'/'source.10d')
                   for name,(key,plane) in LOCALS.items()]
    inputs=[];outputs=[];rows=[];sections={}
    for i,(name,key,plane,source) in enumerate(items):
        member=('diagnostics/' if key=='whole' else 'sections/')+name+'.json'
        alias=f'shape_{i}'; token=f'cut_{i}'
        inputs.append((alias,'10d',a.long_path(source)))
        rows.append(a.inv(token,'manifold.configure_interactive_cutaway',
                          '{source:'+json.dumps(alias)+',plane_abcd:'+json.dumps(plane)+'}'))
        outputs.append('{key:'+json.dumps(member)+',resource:'+token+'.descriptor}')
        sections[name]={'key':key,'member':'outputs/'+member,'sourceLeaf':a.pin(source),
                        'sourceField':a.pin(source.with_suffix('.sdfb')),'planeABCD':plane}
    folder=a.produce(base,a.source(rows,outputs),'native-section-replay.hmc',inputs)
    for name,row in sections.items():
        p=folder/row['member'][8:]
        d=json.loads(p.read_bytes())
        assert d['source_sha256']==row['sourceLeaf']['sha256']
        row.update({'descriptor':a.pin(p),'rawTissueTriangles':d['cut_wall_triangles'],
                    'rawLumenTriangles':d['lumen_triangles'],
                    'nativePickGroups':{str(g['surface_region']):g['iri'] for g in d['pick_groups']}})
        print(name,d['cut_wall_triangles'],d['lumen_triangles'],flush=True)
    a.save(base/'descriptor-registration.json',{'sections':sections})

def measure(tag):
    root=a.HERE/tag
    items=json.loads((root/'descriptor-registration.json').read_bytes())['sections']
    def one(item):
        name,row=item
        proc=run([sys.executable,'-B',str(a.HERE/'native_cap_replay.py'),row['sourceLeaf']['path'],
             row['sourceField']['path'],*map(str,row['planeABCD'])],cwd='C:/github/synth',
             encoding='utf8',capture_output=True,timeout=350)
        if proc.returncode:raise RuntimeError((name,proc.stderr))
        report=json.loads(proc.stdout)
        assert report['rawTissueTriangles']==row['rawTissueTriangles'] and report['rawLumenTriangles']==row['rawLumenTriangles']
        row.update({'replay':report,'genuineLumenTriangles':sum(g['exactContourCentroids'] for g in report['connectedPositiveCapGroups']),
                    'qualifiedTissueTriangles':report['qualifiedTissueCentroids']})
        print(name,row['qualifiedTissueTriangles'],row['genuineLumenTriangles'],flush=True)
        return name,row
    with ThreadPoolExecutor(max_workers=5) as pool:
        measured=dict(pool.map(one,((k,v) for k,v in items.items() if v['key']!='whole')))
    a.save(root/'physical-centroid-replay.json',{'sections':measured})

if __name__=='__main__':
    if sys.argv[1]=='measure':measure(sys.argv[2])
    else:prepare(*sys.argv[1:])
