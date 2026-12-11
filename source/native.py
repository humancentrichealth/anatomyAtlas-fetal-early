# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave59 B field/cut sequencing with W62 registered early-visceral anatomy."""
import argparse
import json
import author as a
from specimens import Fetus,PLANES

def out(key,value):
    return '{key:'+json.dumps(key)+',resource:'+value+'}'

def mount(f,name,groups=None):
    chosen=[(key.replace('_','-'),mesh,color) for key,(mesh,color,group) in f.parts.items()
            if groups is None or group in groups]
    f.rows.append(a.display(name,chosen).replace('shading:"flat"','shading:"smooth"'))
    return name+'.mesh'

def rig(source):
    names=[
      ('early-fetal-posture-root',None,.084,[0,0,0,0]),
      ('cervical-craniocerebral-allometry',0,.033,[.09,.07,-.04,.04]),
      ('thoracic-somatic-allometry',0,.035,[.04,.04,-.03,.03]),
      ('lumbar-visceral-allometry',0,.030,[.04,.04,-.04,.04]),
      ('umbilical-ring-and-midgut-return',3,.013,[.06,.06,-.05,.05]),
      ('right-limb-development',2,.026,[.09,.10,-.08,.08]),
      ('left-limb-development',2,.026,[.09,.10,-.08,.08]),
      (a.TARGETS['ventricle'],1,.068,[0,0,0,0]),
      (a.TARGETS['coelom'],3,.026,[0,0,0,0]),
      (a.TARGETS['renal'],3,.013,[0,0,0,0]),
      ('right-renal-collecting-space',9,.012,[0,0,0,0]),
      ('left-renal-collecting-space',9,.012,[0,0,0,0]),
      ('separate-bladder-urethral-lumen',3,.008,[0,0,0,0]),
      ('separate-anorectal-lumen',3,.011,[0,0,0,0]),
      ('pseudoglandular-tracheobronchial-lumen',2,.016,[0,0,0,0])]
    joints=[]
    for name,parent,length,angular in names:
        obj={'iri':a.IRI+'#'+name,'bone_length_m':length,'swing_twist_rad':angular,
             'solver_regime':0,'confidence_q8':142,'epistemic_tier':6}
        if parent is not None:obj['parent']=parent
        joints.append(obj)
    def objects(items):
        return '['+','.join('{'+','.join(k+':'+json.dumps(v) for k,v in row.items())+'}' for row in items)+']'
    return a.inv('rigged','kinetics.compile_skl2_rig','{source:'+source+',joints:'+objects(joints)+'}')

def stage(tag,ga,field,display_only=False):
    f=Fetus(ga).build()
    outputs=[]
    for key,(mesh,color,group) in f.parts.items():
        asset=key+'_encoded'
        f.rows.append(a.encode(asset,mesh,a.IRI+'#ga'+str(ga)+'-'+key.replace('_','-')))
        outputs.append(out('components/'+key.replace('_','-')+'.10d',asset))
    whole=mount(f,'whole_fetal_stage')
    inside=mount(f,'registered_organ_atlas',{'neural','visceral','renal','pelvic','airway','ossification','transit'})
    outputs.extend([out('views/whole-fetal-stage.png','whole_fetal_stage.turntable_png'),
        out('views/registered-organ-atlas.png','registered_organ_atlas.turntable_png'),
        out('views/registered-organ-atlas.10d','registered_organ_atlas.container_10d')])
    if display_only:
        named=['body_wall','central_neuraxis','peritoneal_boundary','fetal_liver','rotating_midgut_loop']
        chosen=[]
        for i,key in enumerate(named):
            mesh,color,_=f.parts[key]
            tag_=f'open_stage_{i}'
            f.rows.append(a.inv(tag_,'manifold.bisect_plane',
                '{mesh:'+mesh+',plane_origin:[0.000371,0,0],plane_normal:[1,0,0],clear_outer:true,clear_inner:false,fill_cap:false}'))
            f.rows.append(a.inv(tag_+'_weld','manifold.realize_instances',
                               '{instances:{prototype:'+tag_+',points:[[0,0,0]]}}'))
            chosen.append((key.replace('_','-'),tag_+'_weld',color))
        f.rows.append(a.display('registered_midline_open_view',chosen))
        outputs.extend([out('views/registered-midline-open-view.10d','registered_midline_open_view.container_10d'),
                        out('views/registered-midline-open-view.png','registered_midline_open_view.turntable_png')])
        f.rows.extend([
            a.inv('opened_posterior_body','manifold.bisect_plane',
                '{mesh:body_wall.mesh,plane_origin:[0,0,-0.002867],plane_normal:[0,0,1],clear_outer:true,clear_inner:false,fill_cap:false}'),
            a.inv('opened_posterior_wall','manifold.realize_instances',
                '{instances:{prototype:opened_posterior_body,points:[[0,0,0]]}}')])
        shown=[('registered-posterior-cut-wall','opened_posterior_wall',[.88,.65,.59,1.])]
        shown.extend((key.replace('_','-'),mesh,color) for key,(mesh,color,group) in f.parts.items()
                     if group in {'neural','visceral','renal','pelvic','airway','ossification','transit'})
        f.rows.append(a.display('opened_outer_wall_viscera',shown))
        outputs.extend([out('views/opened-outer-wall-viscera.10d','opened_outer_wall_viscera.container_10d'),
                        out('views/opened-outer-wall-viscera.png','opened_outer_wall_viscera.turntable_png')])
    f.rows.append(a.encode('essential',whole,a.IRI))
    if field:
        f.rows.append(a.seal('whole_signed',whole,'unassigned-fetal-mixed-plane-control',56,
                             'fetal-structural-tissue','essential',.004))
        f.rows.append(rig('whole_signed.asset'))
        outputs.extend([out(a.SLUG+'.10d','rigged.container_10d'),out(a.SLUG+'.sdfb','whole_signed.field')])
    else:outputs.append(out('GA'+str(ga).zfill(2)+'.10d','essential'))
    return a.produce(a.HERE/tag,a.source(f.rows,outputs),'fetal-stage-native.hmc')

COMPONENTS={
 'ventricle':['central_neuraxis'],'coelom':['peritoneal_boundary','fetal_liver','rotating_midgut_loop',
             'hepatointestinal_returned_loops'],
 'renal':['right_kidney'],'renal-left':['left_kidney'],'bladder':['bladder_and_urethral_crop'],
 'rectal':['anorectal_crop'],'airway':['airway_tree'],'pleura-right':['right_pleural_reflection'],
 'pleura-left':['left_pleural_reflection']}

def local(tag,key,ga):
    f=Fetus(ga)
    if key=='ventricle':f.neuro()
    elif key in ('renal','renal-left'):f.kidneys()
    elif key in ('bladder','rectal'):f.pelvic()
    elif key=='airway':f.airway()
    else:
        f.serosa();f.viscera();f.gut()
    parts=COMPONENTS[key]
    if len(parts)>1:
        f.rows.append(a.assembly('target_region',[(p,f.parts[p][0]) for p in parts]))
        mesh='target_region.mesh'
    else:mesh=f.parts[parts[0]][0]
    role=a.TARGETS['renal'] if key=='renal-left' else a.TARGETS.get(key,{
        'bladder':'separate-bladder-urethral-lumen','rectal':'separate-anorectal-lumen',
        'airway':'pseudoglandular-tracheobronchial-lumen','pleura-right':'right-pleural-space',
        'pleura-left':'left-pleural-space'}.get(key,key))
    bounds={
       'coelom':[[-18,-7.3,-5.1],[18,12.7,7.2]],
       'ventricle':[[-9,-20,-15],[9,64,6]],
       'bladder':[[-5,-31,0],[5,-18,9]],
       'rectal':[[-3,-31,-11],[3,-14,-4]],
       'airway':[[-16,11,-11],[16,35,6]],
       'pleura-right':[[-17,12,-10],[-8,24,0]],
       'pleura-left':[[8,12,-10],[17,24,0]]}
    refine=['refinement_bounds:'+json.dumps([f.point(p) for p in bounds[key]])] if key in bounds else None
    f.rows.append(a.seal('regional_signed',mesh,role,48,parts[0].replace('_','-'),padding=.003,refine=refine))
    outputs=[out('source.10d','regional_signed.asset'),out('source.sdfb','regional_signed.field')]
    return a.produce(a.HERE/tag,a.source(f.rows,outputs),'fetal-regional-native.hmc')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag')
    p.add_argument('key')
    p.add_argument('--ga',type=int,default=14)
    p.add_argument('--field',action='store_true')
    p.add_argument('--interior',action='store_true')
    args=p.parse_args()
    print(stage(args.tag,args.ga,args.field,args.interior) if args.key=='stage' else local(args.tag,args.key,args.ga))
