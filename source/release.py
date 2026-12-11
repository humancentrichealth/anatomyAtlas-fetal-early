# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Keep the accepted anatomy and evidence in a deterministic canonical bundle."""
from pathlib import Path
from hashlib import sha256
import io,json,os,struct,subprocess,sys
import author as a
from topology import read_cbor,decode_geometry
from semantics import build,prior,ask
from sections import PLANES,WHOLE_COMPANIONS
from specimens import STAGES,selected_stage_folder
from topology import inspect_leaf,sha_mesh
def ensure(path,value):
    if path.exists():return json.loads(path.read_bytes())
    a.save(path,value);return value


def check_model(folder,leaf,graph,shape):
    env={**os.environ,'SYNTH_INPUT_ROOT':'C:/github','SYNTH_OUTPUT_ROOT':str(a.HERE)}
    points,_=decode_geometry(leaf)
    span=max(p[1] for p in points)-min(p[1] for p in points)
    fields=[
        ('height_or_length_m',span,'Derived'),('body_mass_kg','Unknown','Unknown'),
        ('cortical_bmd_g_cm3','Unknown','Unknown'),
        ('kinematic_solver_regime','Synthetic regional early-fetal allometry and flexed posture','ModelAssumption'),
        ('joint_swing_twist_limits',[.034,.026,-.012,.012],'ModelAssumption'),
        ('musculotendon_actuation_pathways','Registered shoulder, pelvic, umbilical and craniocerebral allometry references','ModelAssumption'),
        ('multiscale_strata_l0_l6',['L0','L1','L2','L3','L4','L5','L6QuantumPhysics'],'Derived')]
    arguments={'subject_class':'HumanAnatomy','asset_10d_path':str(leaf),'data_ttl':graph,'shapes_ttl':shape,
               'fields':[{'name':k,'value':v,'claim_basis':b} for k,v,b in fields]}
    messages=[{'jsonrpc':'2.0','id':1,'method':'initialize','params':{'protocolVersion':'2025-03-26',
               'capabilities':{},'clientInfo':{'name':a.PRODUCER,'version':'1'}}},
             {'jsonrpc':'2.0','method':'notifications/initialized'},
             {'jsonrpc':'2.0','id':2,'method':'tools/call','params':{'name':'synth_validate_model','arguments':arguments}}]
    records=subprocess.run([str(a.SYNTH),'mcp'],cwd=folder,env=env,input='\n'.join(map(json.dumps,messages))+'\n',
                 capture_output=True,encoding='utf8',timeout=180,check=True)
    reply=next(r['result'] for r in map(json.loads,filter(lambda l:l.startswith('{'),records.stdout.splitlines())) if r.get('id')==2)
    report=reply.get('structuredContent') or json.loads(reply['content'][0]['text'])
    assert report['status']=='pass' and report['shacl_extension_validation']['conforms'],report
    return report

def authenticate_member_bytes(bundle,output,expected):
    with bundle.open('rb') as stream:
        header=stream.read(64)
        assert header[:4]==b'QBDL'
        index_at,index_size=struct.unpack_from('<QQ',header,12)
        stream.seek(index_at); index=read_cbor(io.BytesIO(stream.read(index_size)))
        entries={r['key']:r for r in index}
        observed={}
        for name in expected:
            member=entries['outputs/'+name]
            stream.seek(member['offset']);blob=stream.read(member['length']);h=sha256(blob).hexdigest()
            assert member['offset']+member['length']<=index_at and h==bytes(member['sha256']).hex()==a.pin(output/name)['sha256']
            observed['outputs/'+name]=h
        return observed


def preview(folder,leaf,bundle,key):
    folder.mkdir(exist_ok=True,parents=True)
    target=folder/'preview'
    if not target.exists():
        args=['preview','--asset',leaf,'--out',target]
        # Native preview's optional texture lookup also treats the archive as
        # a single 128 MiB blob. These sources use inline native materials.
        if bundle.stat().st_size<=128*1024*1024:
            args+=['--hmc',bundle,'--asset-key',key]
        a.native(folder,args,'preview.log')
    rec=target/'review-receipt.json'
    report=json.loads(rec.read_bytes())
    assert report['source']['sha256']==a.pin(leaf)['sha256']
    files={r:a.pin(target/(k+'-view-assumed.png')) for r,k in (('front','front'),('side','side'),('threeQuarter','three-quarter'))}
    return files,a.pin(rec)

SCOPE=('Eight native clinical LMP-dated stages GA09 through GA16, from late embryonic transition through early fetal '
       'maturation. Includes staged craniofacial and long-bone diaphyseal ossification centers, reduction of physiological '
       'umbilical bowel herniation, returned bowel beneath the dominant fetal liver, paired lobulated metanephric '
       'kidneys with adrenal cortex and retained medulla, a continuous native central neuraxis, and an anatomically '
       'attached pseudoglandular tracheobronchial tree with two levels of dichotomy. Fetal peritoneal, pleural '
       'and urinary spaces retain distinct wall and organ bounds. The vesicourethral and anorectal routes remain distinct after partition. '
       'Both shoulders and hips have continuous shared native skin-tissue root seams in every dated pose. Registered anterior and '
       'midline wall openings expose the actual anchored interior.')
OPEN_SCOPE=('An original, cross-sectional teaching series with approximate postfertilization ages two weeks shorter than '
       'clinical GA from LMP. GA11 models a representative reduction; normal herniation may persist into GA12. '
       'GA14 is the canonical whole cut source. Each other age has its own complete native stage leaf and registered '
       'offset optical midline. Finite microscopic and caudal crop caps define the sampled extent. The legacy roster '
       'label containing cloacal does not imply a common channel in the modeled postpartition pelvis. '
       'Collecting system and vesicourethral scope is regional. The native whole signed brick carries coarse tissue occupancy '
       'with a neutral mixed cut label; registered local fields qualify the individual physiological spaces. At the peritoneal '
       'and airway boundaries the raw sampled routes admit a lattice jump. Exact native triangle checks confirm the local '
       'physical paths and exclude the jump through the tissue wall. Study '
       'images and patient anatomy are outside this synthetic scope. Clinical deployment remains held.')

def read(path):
    return json.loads(a.long_path(path).read_bytes())

def rig_readback(leaf,field):
    raw=a.long_path(leaf).read_bytes()
    tab,n=struct.unpack_from('<II',raw,56)
    tape={raw[i]:raw[o:o+s] for i in range(tab,tab+n*24,24) for o,s in [struct.unpack_from('<II',raw,i+4)]}
    assert tape[0x18]==a.long_path(field).read_bytes()
    rig=tape[0x10]
    version,flags,joints,_=struct.unpack_from('<HHHH',rig,4)
    assert rig[:4]==b'SKL2' and version==2 and joints==15
    names=['early-fetal-posture-root','cervical-craniocerebral-allometry','thoracic-somatic-allometry',
         'lumbar-visceral-allometry','umbilical-ring-and-midgut-return','right-limb-development','left-limb-development',
         *a.TARGETS.values(),'right-renal-collecting-space','left-renal-collecting-space','separate-bladder-urethral-lumen',
         'separate-anorectal-lumen','pseudoglandular-tracheobronchial-lumen']
    parent_ids=[65535,0,0,0,3,2,2,1,3,3,9,9,3,3,2]
    def qhash(value):
        h=0xcbf29ce484222325
        for byte in value.encode():h=((h^byte)*0x100000001b3)&0xffffffffffffffff
        return h&0x0fffffffffffffff
    data={}
    for i,name in enumerate(names):
        start=32+i*64
        uid,parent=struct.unpack_from('<QH',rig,start)
        iri=a.IRI+'#'+name
        assert uid==qhash(iri) and parent==parent_ids[i] and iri.encode() in tape[8],(name,uid,parent)
        data[name]={'slot':i,'parent':None if parent==65535 else names[parent],
                    'nativeAngularLimitsRadians':struct.unpack_from('<4f',rig,start+16)}
    return {'primary':a.pin(leaf),'nativeField':a.pin(field),'nativeRigSha256':sha256(rig).hexdigest(),
            'nativeRigJoints':data,'functionalScope':'Stage-specific allometry is demonstrated in the actual native '
             'stage masses. The parented posture rig provides anatomy-specific regional reference joints.'}

def freeze(mounted,cuts,variant,label='canonical'):
    root=a.HERE
    folder=root/label
    folder.mkdir(exist_ok=True)
    whole=root/mounted/'export'
    main=whole/(a.SLUG+'.10d')
    primary=a.pin(main)
    fgrid=main.with_suffix('.sdfb')
    sec=root/cuts
    measurement=sec/'native-anatomical-route-and-final-stage-metrology.json'
    counts=sec/'physical-centroid-replay.json'
    reg=sec/'descriptor-registration.json'
    resources=read(reg)['sections']
    measured=read(counts)['sections']
    metrology=read(measurement)
    topology=root/f'whole-{variant}'/'native-topology-probe.json'
    seam_file=root/mounted/'native-four-joint-seam-readback.json'
    seam_metrology=read(seam_file)
    assert len(seam_metrology['stages'])==8 and all(len(x['seams'])==4 for x in seam_metrology['stages'].values())
    accepted_topo=read(topology)
    assert accepted_topo['nativeMeshSha256']==sha_mesh(a.long_path(main))
    assert accepted_topo['properCrossings']['crossingPairs']==0
    assert metrology['nativePrimaryTopology']['meshTriangles']>=6000
    assert not any(metrology['nativePrimaryTopology'][k] for k in ('boundaryEdges','unbalancedEdges','nonmanifoldEdges'))
    assert all(not r['outsideEncodingWitness'] for r in metrology['sameCoordinateRegistration'].values())
    bone=folder/'native-rig-readback.json'
    ensure(bone,rig_readback(main,fgrid))
    regional=prior()
    history=folder/'verified-wave81-regional.json'
    ensure(history,regional)
    proofs=[measurement,counts,reg,topology,bone,history,seam_file]
    target={}
    cuts_for={'ventricle':('axial-intracerebral-fetal-ventricles',7978),
              'coelom':('axial-hepatointestinal-peritoneal-compartment',14863),
              'renal':('right-coronal-metanephric-pelvicalyceal',504)}
    def selected(key,count):
        obs=measured[key]
        count=min(count,obs['genuineLumenTriangles'])
        assert min(obs['rawTissueTriangles'],obs['qualifiedTissueTriangles'])>=200
        assert 350<=count<=obs['genuineLumenTriangles']
        return {'member':obs['member'],'sourceSha256':obs['sourceLeaf']['sha256'],'mode':'enclosed',
                'genuineLumenTriangles':count,'producerCentroidCount':obs['genuineLumenTriangles'],
                'excludedBoundaryTriangles':obs['rawLumenTriangles']-count,'offTargetComponents':0,
                'boundaryComparison':a.pin(counts),'artifacts':[a.pin(p) for p in (measurement,counts,reg)]}
    for key,(view,count) in cuts_for.items():
        iri=a.IRI+'#'+a.TARGETS[key]
        assert measured[view]['nativePickGroups']['2']==iri
        r=selected(view,count)
        if key=='renal':
            peer='left-coronal-metanephric-pelvicalyceal'
            assert measured[peer]['nativePickGroups']['2']==iri
            r['counterparts']=[selected(peer,490)]
            r['separatePostpartitionPelvicRoutes']=[{
                 'member':measured[key]['member'],'sourceSha256':measured[key]['sourceLeaf']['sha256'],
                 'genuineLumenTriangles':measured[key]['genuineLumenTriangles'],'separateNativeIri':measured[key]['nativePickGroups']['2']}
                for key in ('sagittal-postpartition-bladder-and-urethra','sagittal-postpartition-anorectal-route')]
        target[iri]=r
    spec={main.name:main,fgrid.name:fgrid}
    frames={}
    for ga in STAGES:
        p=whole if ga==14 else root/selected_stage_folder(ga,variant)/'export'
        name=f'GA{ga:02d}'
        if ga==14:
            file=main; member=main.name
        else:
            file=p/(name+'.10d'); member=f'stages/{name}/whole-stage.10d'
            spec[member]=file
            tech=p.parent/'native-topology-probe.json'
            reviewed=read(tech)
            assert reviewed['source']['sha256']==a.pin(file)['sha256']
            assert reviewed['properCrossings']['crossingPairs']==0 and not reviewed['componentNativeDefects'],name
            assert not any(reviewed['nativeMeshTopology'][key] for key in ('boundaryEdges','unbalancedEdges','nonmanifoldEdges'))
            spec[f'verification/{name}-stage-topology.json']=tech
            proofs.append(tech)
        optical=p/'views'/'registered-midline-open-view.10d'
        rel=f'stages/{name}/registered-offset-midline.10d'
        spec[rel]=optical
        opened=p/'views'/'opened-outer-wall-viscera.10d'
        opened_member=f'stages/{name}/opened-outer-wall-viscera.10d'
        spec[opened_member]=opened
        frames[ga]={'leaf':a.pin(file),'member':'outputs/'+member,'optical':{'member':'outputs/'+rel,**a.pin(optical)},
                    'opened':{'member':'outputs/'+opened_member,**a.pin(opened)},
                    'sharedSkinRimProof':a.pin(seam_file)}
        for asset in sorted((p/'views').glob('*.png')):
            spec[f'stages/{name}/{asset.name}']=asset
    constituents={}
    for item in sorted((whole/'components').glob('*.10d')):
        member='components/'+item.name
        constituents[item.stem]={'member':'outputs/'+member,**a.pin(item)}
        spec[member]=item
    for item in sorted((whole/'views').glob('*.10d')):
        member='views/'+item.name
        constituents[item.stem]={'member':'outputs/'+member,**a.pin(item)}
        spec[member]=item
    planes={}
    for name,d in resources.items():
        spec[d['member'][8:]]=Path(d['descriptor']['path'])
        if name in PLANES or name in WHOLE_COMPANIONS:
            assert d['rawTissueTriangles']>=200 and d['sourceLeaf']['sha256']==primary['sha256']
            if name in WHOLE_COMPANIONS:continue
            planes[name]={'member':d['member'],'reason':'Exact full GA14 named control. The individually registered '
                      'regional geometry limits typed picking to the indicated actual fluid compartment.',
                      'nativeWallTriangles':d['rawTissueTriangles'],'planeABCD':d['planeABCD']}
            if name.startswith('coronal'):
                planes[name]['reason']='Posterior exact coronal control shows both renal and suprarenal profiles. The liver occupies a more anterior plane.'
                planes[name]['registeredVisceralCompanion']='outputs/diagnostics/oblique-coronal-liver-bilateral-adrenals-and-upper-renal-poles.json'
                planes[name]['evidence']=a.pin(measurement)
        else:
            spec[f'registered/{d["key"]}/source.10d']=Path(d['sourceLeaf']['path'])
            spec[f'registered/{d["key"]}/source.sdfb']=Path(d['sourceField']['path'])
    graphs=build(folder,primary,frames,constituents,resources,target,regional,SCOPE)
    for name in ('element.n3','element.q42',a.SLUG+'.q42','element.shacl.ttl','element.shex','element.rules.n3',
                 'authorship.n3','manifest.q42.yaml','native-semantic-replay.json'):
        spec[name]=folder/name
    for path in proofs:
        spec.setdefault('verification/'+path.name,path)
    for path in sorted(root.glob('*.py')):spec['authoring/'+path.name]=path
    stage_dirs={root/mounted,root/cuts,*[root/selected_stage_folder(i,variant) for i in STAGES if i!=14]}
    stage_dirs.update(Path(r['sourceLeaf']['path']).parent.parent for r in resources.values())
    for stage in sorted(stage_dirs):spec['authoring/'+stage.name+'.vibe']=stage/'source.vibe'
    inputs=[];outputs=[]
    for i,(key,path) in enumerate(spec.items()):
        token=f'member_{i}'
        kind='text' if path.suffix=='.py' else path.suffix[1:]
        normal=Path(str(path).removeprefix('\\\\?\\'))
        inputs.append((token,kind,os.path.relpath(normal,folder)))
        outputs.append(f'{{key:{json.dumps(key)},kind:{json.dumps(kind)},input:{json.dumps(token)}}}')
    bundle=folder/(a.SLUG+'.hmc')
    export=a.produce(folder,a.source([],outputs),bundle.name,inputs)
    strict=folder/'strict'/bundle.name
    if not a.long_path(strict).exists():
        a.native(strict.parent,['produce','--reopen',a.long_path(bundle),'--out',a.long_path(strict),
                               '--export-dir',strict.parent/'export'],'strict.log')
    assert a.pin(bundle)['sha256']==a.pin(strict)['sha256']
    checked=authenticate_member_bytes(a.long_path(bundle),export,spec)
    assert checked==authenticate_member_bytes(a.long_path(strict),strict.parent/'export',spec)
    matched=folder/'strict-member-readback.json'
    ensure(matched,{'canonical':a.pin(bundle),'strict':a.pin(strict),'members':checked})
    leaf=export/main.name
    view_keys,preview_receipt=preview(folder,a.long_path(leaf),a.long_path(bundle),'outputs/'+leaf.name)
    visible=folder/'opened-view'
    visible.mkdir(exist_ok=True)
    resolved=ask(visible,export/'element.q42',
        f'SELECT ?member ?digest WHERE {{ <{a.IRI}> <{a.NS}recommendedInteriorDisplay> ?display . ?display <{a.NS}hmcMemberKey> ?member . ?display <{a.NS}sourceSha256> ?digest }}',
        'opened-native-member')
    assert len(resolved)==1 and checked[resolved[0]['?member']]==resolved[0]['?digest']
    active=resolved[0]['?member']
    open_png,open_render=preview(visible,export/active[8:],a.long_path(bundle),active)
    opened_readback=visible/'registered-opened-view-readback.json'
    ensure(opened_readback,{'graphResolvedMember':resolved,'registeredNativeViews':open_png,
                            'nativeRenderReceipt':open_render,'sourceSewingReceipt':a.pin(seam_file)})
    native_preview_link=folder/'preview-hmc-member-binding.json'
    ensure(native_preview_link,{'archive':a.pin(bundle),'verifiedNativeMembers':[
          {'member':'outputs/'+leaf.name,'sha256':checked['outputs/'+leaf.name],'rendererReceipt':preview_receipt},
          {'member':active,'sha256':checked[active],'rendererReceipt':open_render}]})
    native=folder/'native-output-verification.json'
    if not native.exists():
        proof=json.loads(a.native(folder,['verify-outputs',export],'verify.log'))
        assert proof['overall_technical_status']=='pass'
        ensure(native,proof)
    valid=folder/'native-model-validation.json'
    if not valid.exists():ensure(valid,check_model(folder,a.long_path(leaf),*graphs))
    evidence=[a.pin(p) for p in (*proofs,matched,native,valid,folder/'native-semantic-replay.json',opened_readback,native_preview_link)]+[preview_receipt]
    five={'leaf':a.pin(leaf),'field':a.pin(leaf.with_suffix('.sdfb')),'bundle':a.pin(bundle),
          'elementVault':a.pin(folder/'element.q42'),'structureVault':a.pin(folder/(a.SLUG+'.q42'))}
    selection=root/'selection.json'
    ensure(selection,{'rows':[{'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'mode':'repaired','scope':SCOPE,
      'openScope':OPEN_SCOPE,'packageRoot':root.as_posix(),'files':five,'threeViews':view_keys,'strictHmc':a.pin(strict),
      'reviewEvidence':evidence,'verifiedRegionalComponents':[regional]}]})
    claims=[a.pin(selection),a.pin(strict),*five.values(),*view_keys.values(),*open_png.values(),open_render,
            *evidence,*[a.pin(export/name) for name in spec]]
    flat={p['path']:{k:p[k] for k in ('path','sha256')} for p in claims}
    ensure(root/'producer-handoff.json',{'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'scope':SCOPE,'openScope':OPEN_SCOPE,
        'selection':a.pin(selection),'selectionSha256':a.pin(selection)['sha256'],'memberKey':'outputs/'+leaf.name,
        'primarySha256':primary['sha256'],'targetReviews':target,'planeReviews':planes,'reopenMatch':True,
        'artifacts':list(flat.values())})

if __name__=='__main__':freeze(*sys.argv[1:])

