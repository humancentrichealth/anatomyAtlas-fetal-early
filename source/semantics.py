# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical N3 and independently compiled native views of fetal preparation semantics."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import author as a
from specimens import STAGES,RETURN_YAW

UB='http://purl.obolibrary.org/obo/UBERON_'
FMA='http://purl.org/sig/ont/fma/fma'
BIO=Path('C:/github/ontology/biomedical')
HEADER=f"""# {a.COPYRIGHT}
# {a.LICENSE} {a.LICENSE_IRI}
@prefix a: <{a.NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
"""
REFERENCES={
 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6549455/':'Serial in-vivo ultrasound prevalence and normal variation of LMP-dated midgut herniation.',
 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9358769/':'3D serial human anatomical reconstruction of the umbilical ring, bowel return and mesenteric relationships.',
 'https://www.ehd.org/virtual-human-embryo/intro.php?stage=23':'Historic Carnegie late-embryonic sample ages and morphology. Carnegie staging uses stage morphology.',
 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5736980/':'Primary light sheet microscopy of the early human pseudoglandular bronchial branching.',
 'https://pubmed.ncbi.nlm.nih.gov/9239824/':'Primary ultrasound and radiographic placement and modeled timing of ossification centers.',
 'https://onlinelibrary.wiley.com/doi/10.1155/2014/735949':'Human fetal mandibular histological development at 12, 14 and 16 weeks.',
 'https://urology.ucsf.edu/sites/default/files/uploaded-files/attachments/1_macroscoopic_wholemounts_1-s2.0-s0301468118300987-main_copy.pdf':'Developmental human urinary and genital tract morphology and separate organ relationships.'}
MAP={
 'right-kidney':('FMA','7204','right kidney'),'left-kidney':('FMA','7205','left kidney'),
 'renal-pelvic-calyceal-context':('FMA','15575','renal pelvis'),
 'urinary-bladder':('FMA','15900','urinary bladder'),'urethral-route':('FMA','19667','urethra'),
 'anorectal-context':('FMA','14544','rectum'),
 'right-primary-bronchus':('FMA','7395','right main bronchus'),
 'left-primary-bronchus':('FMA','7396','left main bronchus'),
 'fetal-liver':('UBERON','0002107','liver'),
 'rotating-midgut-loop':('UBERON','0001045','midgut'),
 'umbilical-ring-context':('UBERON','0002331','umbilical cord'),
 'ventricular-csf-context':('UBERON','0004086','brain ventricle'),
 'spinal-canal-context':('UBERON','0002240','spinal cord'),
 'peritoneal-chamber-context':('FMA','14704','peritoneal cavity'),
 'metanephric-context':('UBERON','0000081','metanephros'),
 'pulmonary-primordia':('UBERON','0002048','lung'),
 'tracheal-trunk':('UBERON','0003126','trachea'),
 'suprarenal-cortex':('UBERON','0001235','adrenal cortex')}

def lit(value):
    return json.dumps(value,ensure_ascii=False)

def ref(name):
    return f'<{a.IRI}#{name}>'

ROOT=f'<{a.IRI}>'

def write(path,data):
    if path.exists():
        assert path.read_text(encoding='utf8')==data
    else:
        with path.open('x',encoding='utf8',newline='\n') as f:f.write(data)

def ask(folder,vault,query,name):
    log=folder/(name+'.log')
    raw=log.read_text(encoding='utf8') if log.exists() else a.native(folder,
        ['sparql','--vault',a.long_path(vault),'--query',query,'--format','json','--limit',256],log.name)
    return json.JSONDecoder().raw_decode(raw.lstrip())[0]['bindings']

def prior():
    root=Path('C:/github/anatomy')
    ledger=root/'working/medical-atlas/production-wave-81/active-release.json'
    row=next(x for x in json.loads(ledger.read_bytes())['jobs'] if x['job']==a.JOB)
    for claim in [*row['files'].values(),*row['reviews']]:
        assert a.pin(root/claim['path'])['sha256']==claim['sha256']
    return {'role':'verified-regional-detail-component',
            **{k:row[k] for k in ('assetId','memberKey','scope','openScope','files','reviews')}}

def build(folder,whole,stages,components,sections,targets,regional,scope):
    rows=[f'{ROOT} a a:EarlyFetalDevelopmentSeries ; dct:creator "Timothy Charles Holborn" ; dct:license <{a.LICENSE_IRI}> ; a:sourceSha256 {lit(whole["sha256"])} ; dct:description {lit(scope)} .']
    for url,caption in REFERENCES.items():
        rows.append(f'{ROOT} dct:source <{url}> . <{url}> rdfs:label {lit(caption)} .')
    for ga,(scale,head,limbs,hernia,maturation) in STAGES.items():
        stage=ref(f'ga{ga:02d}')
        entry=stages[ga]
        rows.append(f'{ROOT} a:hasDatedStage {stage} . {stage} a a:RegisteredFetalReferenceStage ; a:clinicalLmpGestationalAgeWeeks {ga} ; a:approximatePostfertilizationWeeks {ga-2} ; a:modeledHerniationParameter {hernia} ; a:wholeStageSourceSha256 {lit(entry["leaf"]["sha256"])} ; a:hmcMemberKey {lit(entry["member"])} .')
        rows.append(f'{stage} a:authoredMesentericReturnPoseRadians {RETURN_YAW[ga]} .')
        if entry.get('optical'):
            rows.append(f'{stage} a:registeredOpticalSection <{a.IRI}#ga{ga:02d}-open-midline> . {ref(f"ga{ga:02d}-open-midline")} a:hmcMemberKey {lit(entry["optical"]["member"])} ; a:sourceSha256 {lit(entry["optical"]["sha256"])} .')
        if entry.get('opened'):
            rows.append(f'{stage} a:registeredOpenedWallView {ref(f"ga{ga:02d}-opened-outer-wall")} . {ref(f"ga{ga:02d}-opened-outer-wall")} a:hmcMemberKey {lit(entry["opened"]["member"])} ; a:sourceSha256 {lit(entry["opened"]["sha256"])} ; a:removedAnteriorWallPlaneABCD "0 0 1 0.002867" .')
        if entry.get('sharedSkinRimProof'):
            rows.append(f'{stage} a:continuousNativeUpperLimbRootCount 2 ; a:continuousNativeLowerLimbRootCount 2 ; a:sharedNativeSkinRimReceiptSha256 {lit(entry["sharedSkinRimProof"]["sha256"])} .')
    rows.append(f'{ROOT} a:selectedWholeStage {ref("ga14")} ; a:chronologicalConvention "Clinical GA counted from LMP and embryonic age approximately two weeks shorter." .')
    rows.append(f'{ref("ga09")} a:developmentalPhase "Late embryonic transition within clinical GA09" .')
    rows.append(f'{ref("ga11")} a:developmentalPhase "Representative reduction with decreasing cord content; normal variation extends into GA12" .')
    rows.append(f'{ROOT} a:recommendedInteriorDisplay {ref("opened-outer-wall-viscera")} .')
    for label,node in sorted(components.items()):
        rows.append(f'{ROOT} a:hasNativeConstituent {ref(label)} . {ref(label)} a:hmcMemberKey {lit(node["member"])} ; a:sourceSha256 {lit(node["sha256"])} .')
    for name,obs in sections.items():
        rows.append(f'{ROOT} a:hasRegisteredSection {ref(name)} . {ref(name)} a:hmcMemberKey {lit(obs["member"])} ; a:sourceSha256 {lit(obs["sourceLeaf"]["sha256"])} ; a:signedFieldSha256 {lit(obs["sourceField"]["sha256"])} ; a:planeABCD {lit(" ".join(map(str,obs["planeABCD"])))} .')
    for iri,t in targets.items():
        subj=f'<{iri}>'
        rows.append(f'{ROOT} a:namedTarget {subj} . {subj} a:scoredSectionMember {lit(t["member"])} ; a:physicalSourceSha256 {lit(t["sourceSha256"])} ; a:qualifiedLumenTriangles {t["genuineLumenTriangles"]} .')
    ctx=ref(a.TARGETS['renal'])
    rows.extend([
      f'{ctx} a:hasRegisteredSubcompartment {ref("right-renal-collecting-space")}, {ref("left-renal-collecting-space")}, {ref("separate-bladder-urethral-lumen")}, {ref("separate-anorectal-lumen")} .',
      f'{ctx} a:legacyLabelScope "The requested roster name includes cloacal. Across these postpartition specimens the two pelvic outlets are anatomically separate." .',
      f'{ref("separate-bladder-urethral-lumen")} a:connectedFrom {ref("urinary-bladder")} ; a:disjointLumen {ref("separate-anorectal-lumen")} .',
      f'{ref("separate-anorectal-lumen")} a:structureContext {ref("anorectal-context")} .',
      f'{ref("peritoneal-boundary")} a:compartment {ref("peritoneal-chamber-context")} ; a:disjointLumen {ref("right-pleural-space")}, {ref("left-pleural-space")} .',
      f'{ref("rotating-midgut-loop")} a:passesThrough {ref("umbilical-ring-context")} ; a:hasIndependentLumen {ref("bowel-lumen")} .',
      f'{ref("pseudoglandular-tracheobronchial-lumen")} a:hasMainBronchialDaughter {ref("left-primary-bronchus")}, {ref("right-primary-bronchus")} .',
      f'{ref("central-neuraxis")} a:hasRegisteredSubcompartment {ref("ventricular-csf-context")}, {ref("spinal-canal-context")} .'])
    old=f'<{regional["assetId"]}>'
    rows.append(f'{ROOT} a:hasVerifiedRegionalDetail {old} . {old} a:hmcMemberKey {lit(regional["memberKey"])} .')
    for k,v in regional['files'].items():rows.append(f'{old} a:{k}Sha256 {lit(v["sha256"])} .')
    def map_one(pair):
        key,(ontology,number,label)=pair
        uri=(FMA if ontology=='FMA' else UB)+number
        vault=BIO/('FMA/fma.q42' if ontology=='FMA' else 'uberon/uberon.q42')
        found=ask(folder,vault,f'SELECT ?label WHERE {{ <{uri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}',key+'-ontology')
        assert any(item['?label'].lower().split('@')[0].strip('"')==label for item in found),(key,found)
        return f'{ref(key)} a:anatomicalStructureReference <{uri}> .',{'subject':key,'iri':uri,'nativeVault':str(vault),'acceptedLabel':label,'nativeLabels':found}
    with ThreadPoolExecutor(max_workers=5) as pool:
        checked=list(pool.map(map_one,MAP.items()))
    rows.extend(x[0] for x in checked)
    graph=HEADER+'\n'.join(rows)+'\n'
    shape=HEADER+f'''@prefix sh: <http://www.w3.org/ns/shacl#> .
a:FetalAgeSeriesShape a sh:NodeShape ; sh:targetNode {ROOT} ;
  sh:property [ sh:path a:hasDatedStage ; sh:minCount 8 ; sh:maxCount 8 ; sh:nodeKind sh:IRI ] ;
  sh:property [ sh:path a:namedTarget ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI ] .
'''
    write(folder/'element.n3',graph)
    write(folder/'element.shacl.ttl',shape)
    write(folder/'element.shex',HEADER+'<FetalAgeSeriesShape> { a:hasDatedStage IRI{8} ; a:namedTarget IRI{3} }\n')
    write(folder/'element.rules.n3',HEADER+'{ ?specimen a:hasDatedStage ?stage . ?stage a:clinicalLmpGestationalAgeWeeks ?week . } => { ?specimen a:hasClinicalDate ?week . } .\n')
    write(folder/'authorship.n3',HEADER+f'{ROOT} dct:creator "Timothy Charles Holborn" ; dct:license <{a.LICENSE_IRI}> .\n')
    layers=['Native signed fetal tissue and cavity fields','Early fetal longitudinal allometry and posture',
            'Visceral tissue and serosal membranes','Molecular scale context','Regional organogenesis',
            'Clinical LMP stage chronology','L6QuantumPhysics']
    manifest=[f'# {a.COPYRIGHT}',f'# {a.LICENSE} {a.LICENSE_IRI}','schema: yaml-ld-q42/v2','id: '+lit(a.IRI),'strata:']
    manifest.extend(f'  {("L"+str(i)) if i<6 else "L6QuantumPhysics"}: {lit(v)}' for i,v in enumerate(layers))
    write(folder/'manifest.q42.yaml','\n'.join(manifest)+'\n')
    vaults={}
    for role,stem in [('element','element'),('structure',a.SLUG)]:
        vault=folder/(stem+'.q42')
        if not a.long_path(vault).exists():a.native(folder,['compile','--source',folder/'element.n3','--out',a.long_path(vault),'--format','n3'],role+'-compile.log')
        found=ask(folder,vault,f'SELECT ?s ?ga ?pf WHERE {{ {ROOT} <{a.NS}hasDatedStage> ?s . ?s <{a.NS}clinicalLmpGestationalAgeWeeks> ?ga . ?s <{a.NS}approximatePostfertilizationWeeks> ?pf }}',role+'-age-readback')
        actual=ask(folder,vault,f'SELECT ?t ?n WHERE {{ {ROOT} <{a.NS}namedTarget> ?t . ?t <{a.NS}qualifiedLumenTriangles> ?n }}',role+'-target-readback')
        mapped=ask(folder,vault,f'SELECT ?s ?iri WHERE {{ ?s <{a.NS}anatomicalStructureReference> ?iri }}',role+'-mapped-readback')
        assert len(found)==8 and len(actual)==3 and len(mapped)==len(MAP)
        vaults[role]={'nativeVault':a.pin(vault),'dates':found,'targetCounts':actual,'anatomicalLinks':mapped}
    path=folder/'native-semantic-replay.json'
    if not path.exists():a.save(path,{'nativeVaults':vaults,'authoritativeMappings':[x[1] for x in checked]})
    return graph,shape
