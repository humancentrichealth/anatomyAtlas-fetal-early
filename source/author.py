# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave59 Template B histology sequencing and Wave80 evidence-shell adaptation."""
from hashlib import sha256
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json
import os
import subprocess
import sys

HERE=Path(__file__).resolve().parent
SYNTH=Path('C:/github/synth/target-prod/debug/synth.exe')
SYNTH_SHA='8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04'
JOB='FETAL-EARLY'
PRODUCER='w83-p4-fetal-early-ga09-ga16-complete'
SLUG='human-early-fetal-ga09-to-ga16-craniofacial-ossification-midgut-retraction-lobulated-metanephros-suprarenal-cortex-and-bronchial-tree-series-skl2'
IRI=f'urn:qualia:anatomy:medical-atlas:development:fetal:{SLUG}:r3'
COPYRIGHT='Copyright (c) 2026 Timothy Charles Holborn'
LICENSE='CC BY-NC-ND 4.0'
LICENSE_IRI='https://creativecommons.org/licenses/by-nc-nd/4.0/'
RIGHTS={'copyright':COPYRIGHT,'license':LICENSE,'licenseIri':LICENSE_IRI}
HEADER=f'// {COPYRIGHT}\n// {LICENSE} {LICENSE_IRI}'
NS='https://schema.qualiadb.org/medical-atlas#'
TARGETS={'ventricle':'early-fetal-craniospinal-ventricular-csf-lumen','coelom':'early-fetal-pleuroperitoneal-hepatointestinal-coelom','renal':'early-fetal-metanephric-pelvicalyceal-and-cloacal-lumen'}


def long_path(p):
    path=Path(p).absolute()
    if os.name=='nt' and len(str(path))>=248 and not str(path).startswith('\\\\?\\'):
        return Path('\\\\?\\'+str(path))
    return path


def pin(path):
    path=Path(path).absolute(); native=long_path(path); data=native.read_bytes()
    return {'path':str(native) if native!=path else path.as_posix(),'sha256':sha256(data).hexdigest(),'bytes':len(data)}


def save(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    data=json.dumps({**RIGHTS,**value},indent=2,ensure_ascii=False)+'\n'
    with path.open('x',encoding='utf8',newline='\n') as f: f.write(data)


def native(folder,args,log):
    folder.mkdir(parents=True,exist_ok=True)
    assert pin(SYNTH)['sha256']==SYNTH_SHA
    env={**os.environ,'SYNTH_INPUT_ROOT':'C:/github','SYNTH_OUTPUT_ROOT':str(HERE)}
    out=subprocess.run([str(SYNTH),*map(str,args)],env=env,cwd=folder,capture_output=True,encoding='utf8',timeout=2400)
    with (folder/log).open('x',encoding='utf8') as f: f.write(out.stdout+'\n'+out.stderr)
    if out.returncode: raise RuntimeError(out.stderr)
    return out.stdout


def inv(name,operation,args):
    return f'let {name} = capability.invoke("hypermedia.{operation}",{args});'


def loft(name,rings,caps,samples=2,mode='cubic'):
    rings=[[[round(x,9) for x in p] for p in ring] for ring in rings]
    return inv(name,'manifold.loft','{sections:'+json.dumps(rings,separators=(',',':'))+
               f',interpolation:"{mode}",samples:{samples},caps:{str(caps).lower()}}}')


def assembly(name,parts):
    return inv(name,'manifold.sweep_assembly_profile','{title:"'+name+'",parts:['+
               ','.join(f'{{key:"{key}",mesh:{var}}}' for key,var in parts)+']}')


def source(rows,outputs):
    return '\n'.join([HEADER,'requires [capability("capability.invoke")];',*rows,
                      'let mut asset={files:['+',\n'.join(outputs)+']};',''])


def encode(name,mesh,iri):
    return inv(name,'manifold.compile_10d',f'{{mesh:{mesh},entity_iri:"{iri}"}}')


def produce(folder,vibe,name,inputs=()):
    folder.mkdir(parents=True,exist_ok=True)
    code=folder/'source.vibe'
    if code.exists(): assert code.read_text(encoding='utf8')==vibe
    else: code.write_text(vibe,encoding='utf8',newline='\n')
    bundle=folder/name; out=folder/'export'
    if bundle.exists(): return out
    args=['produce','--profile','files','--quality-profile','production16','--source',code,'--out',bundle,'--export-dir',out]
    for key,kind,path in inputs: args.extend(['--input',key,kind,path])
    native(folder,args,'produce.log')
    return out



def seal(name,mesh,target,resolution,wall,base=None,padding=.003,refine=None):
    args={ 'entity_iri':IRI,'wall_iri':IRI+'#'+wall,'lumen_iri':IRI+'#'+target,
           'resolution':resolution,'padding':padding,'narrow_band_voxels':4.0 }
    items=['mesh:'+mesh]
    if base:
        items.append('base_10d:'+base)
        del args['entity_iri']
    items.extend(k+':'+json.dumps(v) for k,v in args.items())
    if refine:items.extend(''+s for s in refine)
    return inv(name,'manifold.seal_sdf_brick_10d','{'+','.join(items)+'}')


def display(tag,parts):
    props=','.join('{key:'+json.dumps(key)+',mesh:'+name+',color:'+json.dumps(color)+',shading:"flat"}'
                   for key,name,color in parts)
    return inv(tag,'manifold.sweep_assembly_profile','{title:'+json.dumps(tag.replace('_',' '))+',parts:['+props+']}')
