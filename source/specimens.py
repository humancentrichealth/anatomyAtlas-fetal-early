# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Synthetic, separately dated clinical GA09–16 developmental preparations."""
from math import sin,cos,exp,sqrt,tau,dist,atan2
from importlib.util import spec_from_file_location,module_from_spec
import author as a
from seam import linked_body

REFERENCE=a.HERE.parents[1]/'anatomy-wave62/fetal-early-organs-r2/author.py'
_spec=spec_from_file_location('prior_regional',REFERENCE)
r62=module_from_spec(_spec)
_spec.loader.exec_module(r62)

STAGES={
 9:(.246,1.22,.65,1.0,.18),
 10:(.322,1.18,.73,.92,.26),
 11:(.442,1.14,.80,.66,.41),
 12:(.580,1.10,.86,0.,.59),
 13:(.718,1.05,.91,0.,.77),
 14:(.860,1.,1.,0.,.85),
 15:(.980,.96,1.06,0.,.92),
 16:(1.125,.92,1.12,0.,1.),
}
RETURN_YAW={9:.49,10:.34,11:.16,12:0.,13:0.,14:0.,15:0.,16:0.}

def selected_stage_folder(age,series_revision):
    variant='k' if age in (9,15,16) and series_revision=='j' else series_revision
    if series_revision=='p' and age<=13:
        variant='q'
    return f'stage-GA{age:02d}-{variant}'
PLANES={
 'midsagittal-ga09-to-ga16-midgut-retraction-and-brain':[1,0,0,0],
 'coronal-fetal-liver-adrenals-and-lobulated-kidneys':[0,0,1,.006105],
 'axial-early-fetal-thoracoabdominal-viscera':[0,1,0,.00258],
}
COLORS={'skin':[.91,.69,.61,1.],'brain':[.75,.50,.64,1.],'csf':[.31,.63,.79,1.],
 'gut':[.86,.64,.34,1.],'liver':[.60,.24,.30,1.],'kidney':[.56,.32,.49,1.],
 'adrenal':[.92,.71,.27,1.],'medulla':[.64,.33,.36,1.],'lung':[.47,.53,.72,1.],
 'airway':[.38,.74,.72,1.],'bone':[.89,.86,.66,1.],'bladder':[.67,.57,.78,1.],
 'heart':[.78,.28,.37,1.],'serosa':[.77,.78,.69,1.]}

def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def times(p,s):return tuple(x*s for x in p)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def unit(v):return times(v,1/sqrt(sum(x*x for x in v)))

class Fetus:
    def __init__(self,ga):
        self.ga=ga
        self.size,self.head,self.limb,self.hernia,self.maturity=STAGES[ga]
        self.rows=[]
        self.parts={}

    def point(self,p):
        x,y,z=p
        skull=max(0,min(1,(y-29)/10))
        y=29+(y-29)*(1+(self.head-1)*skull) if y>29 else y
        return (self.size*x*(1+(self.head-1)*skull)*.001,self.size*y*.001,
                self.size*z*(1+(self.head-1)*skull)*.001)

    def loft(self,name,grid,reverse=False,caps=True,samples=2):
        rings=[[self.point(p) for p in row] for row in grid]
        self.rows.append(a.loft(name,rings[::-1] if reverse else rings,caps,samples))
        return name

    def rect(self,name,rows,role,group,n=56,ripple=.035):
        return self.keep(name,self.skin_ring(rows,n,ripple),role,group)

    def skin_ring(self,rows,n=64,ripple=.05):
        result=[]
        for y,x,z,u,v in rows:
            sections=[]
            for j in range(n):
                t=j*tau/n
                rad=1+ripple*(.60*cos(3*t+.6)+.4*cos(5*t-.37))
                sections.append((x+rad*u*cos(t),y,z+rad*v*sin(t)))
            result.append(sections)
        return result

    def keep(self,name,rings,role,group):
        self.loft(name,rings)
        self.parts[name]=(name,COLORS[role],group)
        return name

    def wrap(self,name,outer,inner,role,group):
        self.loft(name+'_tissue',outer)
        self.loft(name+'_negative',inner,True)
        self.rows.append(a.assembly(name,[(name+'-tissue',name+'_tissue'),(name+'-space',name+'_negative')]))
        self.parts[name]=(name+'.mesh',COLORS[role],group)
        return name+'.mesh'

    def material(self,name,parts,role,group):
        self.rows.append(a.assembly(name,[(part,part) for part in parts]))
        self.parts[name]=(name+'.mesh',COLORS[role],group)
        return name+'.mesh'

    def bones(self):
        if self.ga<10:return
        groups=[
          ('mandibular-center',[(.9,38.8,8.35),(2.6,39.0,8.9),(5.3,40.0,8.65)],.55),
          ('maxillary-center',[(1.3,42.2,12),(3.3,41.5,11.8),(5.1,41,11.0)],.58),
          ('frontal-center',[(3,52,12.2),(3,54.9,11.95),(2.5,57.5,11.1)],.62),
          ('clavicular-center',[(3.5,24.0,4.3),(6.5,24.0,4.15),(8.4,24.0,3.55)],.58)]
        for side,key in [(-1,'right'),(1,'left')]:
            for name,stations,radius in groups:
                if self.ga<11 and name=='frontal-center':continue
                self.keep(key+'_'+name.replace('-','_'),sweep([(side*x,y,z) for x,y,z in stations],
                    [.32,radius*(.65+.35*self.maturity),.35],24),'bone','ossification')

    def body(self):
        rows=[
         (-32,0,-4.25,1.1,2.6),(-30,0,-3.9,6.8,8.2),(-26,0,-2.7,13.0,12.0),(-19,0,-2.2,17.2,14.3),
         (-15,0,-1.02,20.8,16.5),(-13.5,0,-.73,21.4,17.1),(-12,0,-.65,21.8,17.5),(-9.8,0,-.65,22.1,18.0),
         (-5,0,-.80,22.1,18.8),(3,0,-.6,21.3,17.2),(10,0,-1.75,19.7,15.2),
         (17,0,-2.6,19.0,15.1),(23,0,-2.8,18.0,14.1),(27,0,-3.2,12.8,10.9),
         (31,0,-4,8.9,8.2),(34,0,-3,10.1,9.7),(37,0,-2.0,12.8,12.1),
         (40,0,-1.2,15.7,15.1),(45,0,-.2,18.1,16.8),(51,0,-1.3,20.1,17.3),
         (57,0,-2.5,18.9,15.8),(62,0,-3.5,15.2,12.8),(66,0,-4.4,10.4,8.8),(68,0,-4.8,5.0,4.2),
         (68.7,0,-5,.65,.62)]
        def face(rings):
            converted=[]
            for ring in rings:
                converted.append([(x,y,z+5.2*exp(-((y-44.8)/2.5)**2-(x/2.25)**2)
                                   +1.8*exp(-((y-38.8)/2.3)**2-(x/3.5)**2)
                                   +self.hernia*15.4*exp(-((y+13.0)/4.3)**2-(x/6.35)**2) if z>8 else z)
                                  for x,y,z in ring])
            return converted
        outer=face(self.skin_ring(rows,88,.055))
        # Body-wall support space for registered teaching organs. Its wall is a
        # body-wall crop, with organ and serosal compartments independently defined.
        inner=[]
        for grid,station in zip(outer,rows):
            y,x,z,rx,_=station
            # A deeper subcutaneous reflection under the hip port retains a
            # continuous tissue separation through the caudolateral pelvic taper.
            relief=.23*exp(-((y+28.0)/3.8)**2)
            inner.append([(x+.947*(q[0]-x)*(1-relief*min(1.,abs(q[0]-x)/max(rx*.68,.5))),
                           y,z+.946*(q[2]-z)) for q in grid])
        inner[0]=[(x,y+.67,z) for x,y,z in inner[0]]
        inner[-1]=[(x,y-.60,z) for x,y,z in inner[-1]]
        openings={}
        for side,token in [(-1,'right'),(1,'left')]:
            for limb,key,extension in self.limbs(side,token):
                level=next(i for i,datum in enumerate(rows) if datum[0]==(17 if limb=='arm' else -26))
                centre=4 if side>0 else 40
                openings.setdefault(level,[]).append((key,centre-7,14,extension))
        integrated,self.limb_port_seams=linked_body(self,outer,openings)
        self.loft('body_wall_negative',inner,True)
        self.rows.append(a.assembly('body_wall',[('fused-skin-with-limbs',integrated),('inner-body-wall','body_wall_negative')]))
        self.parts['body_wall']=('body_wall.mesh',COLORS['skin'],'surface')

    def limbs(self,side,token):
        # The distal sleeve retains the original volume and internal ossification
        # stations. Its exterior is joined to a true portal in the trunk.
        for limb,centres,rr in [
            ('arm',[(20.5,22,1),(24.2,18,3.1),(27.2,12,5),(28,8,9),(28,9,14),(27,13,17),(25,16,18)],
             [2.0,4.4,4.0,3.7,3.2,3.5,1.90]),
            ('leg',[(14.2,-25,4.5),(18.0,-29,6.4),(21,-31,10),(21,-33,15),(19,-35,18),(17,-38,18),(14,-40,20)],
             [1.9,4.4,4.9,4.2,3.2,3.0,1.65])]:
            origin=centres[0]
            p=[(side*(origin[0]+(x-origin[0])*self.limb),origin[1]+(y-origin[1])*self.limb,
                 origin[2]+(z-origin[2])*self.limb) for x,y,z in centres]
            rings=sweep(p,rr,44)
            inner=[[plus(c,times(minus(q,c),.68)) for q in ring] for c,ring in zip(p,rings)]
            inner=inner[1:]
            inner[0]=[plus(q,times(minus(p[2],p[1]),.075)) for q in inner[0]]
            inner[-1]=[plus(q,times(minus(p[-2],p[-1]),.22)) for q in inner[-1]]
            key=token+'_'+limb
            name=key+'_deep_limit'
            self.loft(name,inner,True)
            self.parts[name]=(name,COLORS['skin'],'limbs')
            if self.ga>=11:
                for position,indices in [('proximal',(1,2,3)),('distal',(3,4,5))]:
                    n=token+'_'+limb+'_'+position+'_diaphyseal_center'
                    q=[p[i] for i in indices]
                    q=[plus(q[0],times(minus(q[1],q[0]),.14)),q[1],
                       plus(q[1],times(minus(q[2],q[1]),.67))]
                    self.keep(n,sweep(q,[.37,.73+.34*self.maturity,.34],24),'bone','ossification')
            # The outward ring winding follows the newly attached portal even
            # though the branch is lofted from distal to proximal.
            outer_rings=sweep(p,[*rr],30)
            yield limb,key,[row[::-1] for row in outer_rings[1:][::-1]]

    def neuro(self):
        # An unbroken native ventricular canal profile from spinal canal
        # through fourth/third ventricle into the forebrain teaching crop.
        brain=[
          (33,0,-4,3.5,3.2),(34,0,-4,4.5,4.8),(36,0,-3.2,7.2,7.1),
          (39,0,-2.8,9,9),(43,0,-1,12.5,11),(49,0,-1.5,15.4,12.1),
          (54,0,-2.8,15.8,12.8),(59,0,-3.5,13.2,10.1),(63,0,-4.1,9.2,7.8),
          (65,0,-4.8,5.3,4.0),(65.8,0,-5,.70,.65)]
        cord=[(-20,0,-10.3,.33,.39),(-18,0,-11.7,.94,1.05),(-14,0,-12.4,1.62,1.47),
              (-8,0,-12,1.66,1.5),(0,0,-12.7,1.77,1.58),(9,0,-12.1,1.82,1.60),
              (17,0,-11.5,1.95,1.62),(25,0,-9.1,1.90,1.62),(30,0,-6.8,2.52,2.2)]
        central=[(-16.8,0,-12.16,.27,.28),(-15,0,-12.22,.46,.52),(-8,0,-12,.55,.49),
            (0,0,-12.7,.64,.56),(9,0,-12.1,.64,.56),(17,0,-11.5,.72,.55),(25,0,-9.1,.77,.63),
            (30,0,-6.8,.88,.72),(33,0,-4.2,1.07,.94),(36,0,-3.4,2.05,2.31),
            (39,0,-3.1,2.77,2.86),(42,0,-3.3,1.48,1.39),(45,0,-2.8,1.96,2.30)]
        for y,xx,zz,rx,rz in [(48,0,-2.4,4.9,4.6),(51,0,-2.1,7.1,5.9),(54,0,-2.8,7.8,5.5),
                               (57,0,-3.3,6.1,4.9),(60,0,-3.9,4.0,3.4),(62,0,-4.1,1.0,.9)]:
            central.append((y,xx,zz,rx,rz))
        return self.wrap('central_neuraxis',self.skin_ring(cord+brain,84,.075),
                         self.skin_ring(central,84,.13),'brain','neural')

    def kidneys(self):
        for sign,token in [(-1,'right'),(1,'left')]:
            g=12 if self.ga<=12 else 14 if self.ga<=14 else 16
            sg={12:.83,14:1.,16:1.25}[g]
            target=[(sign*3.45,-4.1,-1.75),(sign*3.45,-4.1,-1.75)]
            def seat(inner):
                return [[plus(times(p,1000/sg),target[inner]) for p in ring] for ring in r62.kidney(sign,g,inner)]
            # The W62 cutter has side-dependent winding. Reverse inward only
            # if its cross-oriented native station order requires it.
            raw=seat(True)
            self.wrap(token+'_kidney',seat(False),raw,'kidney','renal')
            pos=sign*11.4
            outer=self.skin_ring([(-2.9,pos,-8.6,1.45,1.75),(-1.8,pos,-8.65,3.30,2.3),
                 (-.1,pos*.97,-8.7,3.20,2.2),(2.6,pos*.94,-9.1,2.55,1.75),(3.9,pos*.92,-9.35,1.4,1.1),
                 (4.1,pos*.92,-9.3,.45,.40)],52,.2)
            inner=self.skin_ring([(-1.50,pos,-8.7,.82,.72),(-.6,pos,-8.8,1.43,1.12),
                (.9,pos*.97,-8.8,1.47,.95),(2.65,pos*.94,-9.05,.75,.58)],52,.12)
            self.wrap(token+'_suprarenal_cortex',outer,inner,'adrenal','renal')
            # Retain physical inner medulla as a separate smaller apposed tissue.
            pos0=(pos,.45,-8.9)
            med=[[(pos0[0]+.92*(x-pos0[0]),pos0[1]+.92*(y-pos0[1]),pos0[2]+.92*(z-pos0[2]))
                  for x,y,z in ring] for ring in inner]
            self.keep(token+'_suprarenal_medulla',med,'medulla','renal')

    def serosa(self):
        outer=[(-19.55,0,3.4,2.6,3.2),(-18.8,0,3.7,8.6,6.1),(-17,0,4.3,12.8,7.8),
         (-14.2,0,4.75,14.8,8.4),(-12.5,0,4.93,15.,8.67),
         (-11,0,5.1,15.1,8.9),(-5,0,5.9,16.3,8.7),(2,-.6,5.0,16.2,8.7),
         (7,-.6,4.5,15.3,8.2),(10,-.6,4.8,12.3,7.7),(11.7,-.9,4.6,6.5,4.9),
         (12.3,-1.0,4.6,2.4,2.4)]
        surface=self.skin_ring(outer,72,.055)
        outer_with_cord=[[(x,y,z+self.hernia*15.9*exp(-((y+13.0)/3.40)**2-(x/6.15)**2) if z>7.0 else z)
                        for x,y,z in row] for row in surface]
        inner=[]
        for row,station in zip(outer_with_cord,outer):
            y,x,z,*_=station
            inner.append([(x+.898*(q[0]-x),y,z+.883*(q[2]-z)) for q in row])
        inner[0]=[(x,y+.72,z) for x,y,z in inner[0]]
        inner[-1]=[(x,y-.72,z) for x,y,z in inner[-1]]
        self.wrap('peritoneal_boundary',outer_with_cord,inner,'serosa','serosa')
        for sign,token in [(-1,'right'),(1,'left')]:
            external=[(12.55,sign*14.80,-5.70,.60,1.20),(14.2,sign*14.80,-5.70,.82,1.94),
                       (16.6,sign*14.81,-5.68,.88,2.22),(18.6,sign*14.81,-5.69,.87,2.12),
                       (20.8,sign*14.75,-5.70,.76,1.97),(22.6,sign*14.71,-5.71,.58,1.29)]
            internal=[(y+.62 if i==0 else y-.61 if i==len(external)-1 else y,x,z,u*.58,v*.72)
                      for i,(y,x,z,u,v) in enumerate(external)]
            self.wrap(token+'_pleural_reflection',self.skin_ring(external,56,.07),
                      self.skin_ring(internal,56,.07),'serosa','serosa')

    def viscera(self):
        liver=[(-5.7,-3.4,6.3,3.9,2.6),(-4.4,-3.25,6.4,7.2,4.6),(-1.9,-2.8,6.4,10.3,5.8),
          (1.8,-1.9,6.2,12.2,5.8),(4.7,-1.6,5.8,11.8,5.4),(7.3,-1.1,5.3,10.5,4.55),
          (9.3,-1.4,5.0,8.1,3.52),(10.5,-2.7,5.3,4.0,2.4),(10.9,-3.2,5.6,1.1,1.2)]
        self.rect('fetal_liver',liver,'liver','visceral',n=72,ripple=.10)
        heart=[(12.8,-.7,7.7,1.35,1.05),(14,-1.5,7.7,2.8,2.05),(16.3,-1.25,7.1,3.9,2.8),
               (19.1,-.7,6.6,4.2,2.7),(21,.2,6.25,2.3,1.8),(22,.45,6.4,.86,.86)]
        self.rect('fetal_heart',heart,'heart','visceral',n=56,ripple=.12)

    def pelvic(self):
        bladder=[(-29.0,0,1.75,.40,.36),(-27.6,0,2.15,.73,.76),(-26.8,0,2.55,.81,.88),
                 (-25.90,0,3.0,.76,.9),(-24.8,0,3.4,1.11,1.3),(-23.65,0,3.75,2.72,2.1),
                 (-22.3,0,4.05,3.45,2.9),(-20.75,0,4.1,3.65,2.86),(-19.85,0,3.85,2.2,1.8)]
        inner=[(y+.99 if i==0 else y-.76 if i==len(bladder)-1 else y,x,z,.59*u,.56*v)
               for i,(y,x,z,u,v) in enumerate(bladder)]
        self.wrap('bladder_and_urethral_crop',self.skin_ring(bladder,64,.035),
                  self.skin_ring(inner,64,.03),'bladder','pelvic')
        rectum=[(-29.8,0,-5.6,.48,.62),(-28,0,-6.3,.94,.94),(-26,0,-6.9,1.34,1.30),
                (-23.1,0,-7.1,1.73,1.45),(-19.7,0,-7.23,1.95,1.52),(-17.1,0,-7.32,1.87,1.42),
                (-15.9,0,-7.39,1.25,1.15)]
        inner_rect=[(y+.75 if i==0 else y-.67 if i==len(rectum)-1 else y,x,z,.65*u,.65*v)
                    for i,(y,x,z,u,v) in enumerate(rectum)]
        self.wrap('anorectal_crop',self.skin_ring(rectum,56,.040),self.skin_ring(inner_rect,56,.038),'gut','pelvic')

    def gut(self):
        # Two limbs of the primary midgut loop share one footprint and
        # one distal bend. The physiological protrusion returns medially over
        # the modeled sample; the later abdomen also gains distinct bowel loops.
        h=self.hernia
        cord_route=[(-5,-9,5.3),(-3.5,-10.8,6.8),(-2.5,-12,9+5*h),
          (-2.2,-12.85,10+10*h),(-.75,-13.25,10.3+14*h),
          (1.25,-13.10,10.3+13.5*h),(2.7,-12.4,9.5+9*h),(3.9,-11.5,8.7+3*h),
          (6,-10.8,7.35),(7.5,-10,5.45)]
        # Stage-local reorientation around the mesenteric transit axis.
        # This deformation illustrates return without assuming one rigid
        # physiological 270 degree movement shared by all loops.
        rotated=[]
        for x,y,z in cord_route:
            turn=RETURN_YAW[self.ga]*max(0.,min(1.,(z-8.)/7.5))
            v=y+12.8
            rotated.append((x*cos(turn)-v*sin(turn),-12.8+x*sin(turn)+v*cos(turn),z))
        cord_route=rotated
        radius=.99+.28*self.maturity
        dock=19.25+15.5*h
        self.keep('umbilical_cord_stump',sweep([(0,-12.3,dock),(0,-12.5,dock+2.3),
                (.30,-12.8,dock+5.0),(.55,-13,dock+6.8)],[1.23,1.65,1.4,1.2],48),'skin','transit')
        radial=[radius*.88,radius,radius,radius*.75,radius*.67,radius*.67,radius*.75,radius,radius,radius*.85]
        inroute=cord_route.copy()
        inroute[0]=plus(cord_route[0],times(minus(cord_route[1],cord_route[0]),.20))
        inroute[-1]=plus(cord_route[-1],times(minus(cord_route[-2],cord_route[-1]),.20))
        if h:
            native=sweep(cord_route,radial,40,(0,1,0))
            lumen=[[plus(i,times(minus(v,o),.59)) for v in row] for i,o,row in zip(inroute,cord_route,native)]
        else:
            native=sweep(cord_route,radial,48)
            lumen=sweep(inroute,[r*.58 for r in radial],48)
        self.wrap('rotating_midgut_loop',native,lumen,'gut','visceral')
        if self.ga>=12:
            points=[(-8.6,-9.0,7.4),(-9.4,-10.7,8.1),(-8.8,-13.35,8.47),(-7.35,-15.2,8.7),
                    (-5.6,-16.05,8.75),(-3.3,-15.9,8.4),(-1.6,-15.3,7.4),(-.4,-15.86,5.9),
                    (1.30,-16.60,5.4),(3.40,-16.80,5.7),(5.55,-15.80,6.2),(7.44,-14.5,5.8),
                    (8.92,-13.1,4.6),(9.15,-12.3,3.15)]
            self.keep('hepatointestinal_returned_loops',sweep(points,[1.17+.15*cos(i*.35) for i in range(len(points))],48),
                      'gut','visceral')

    def airway(self):
        # The parent ring is split at two identical shared seams, not overlaid
        # with independently closed cylinders. Child lumina share the carina.
        def split(ring):
            count=len(ring)
            i,j=count//4,3*count//4
            chord=[plus(times(ring[i],1-k/(count//4)),times(ring[j],k/(count//4))) for k in range(1,count//4)]
            return ring[i:j+1]+chord[::-1],ring[j:]+ring[:i+1]+chord
        def split_sideways(ring):
            count=len(ring)
            x=sum(q[0] for q in ring)/count
            z=sum(q[2] for q in ring)/count
            upper=min((i for i,q in enumerate(ring) if q[2]>z),key=lambda i:abs(ring[i][0]-x))
            lower=min((i for i,q in enumerate(ring) if q[2]<z),key=lambda i:abs(ring[i][0]-x))
            i,j=sorted([upper,lower])
            chord=[plus(times(ring[i],1-k/5),times(ring[j],k/5)) for k in range(1,5)]
            halves=(ring[i:j+1]+chord[::-1],ring[j:]+ring[:i+1]+chord)
            return sorted(halves,key=lambda row:sum(q[0] for q in row)/len(row))
        def advance(ref,y,x,z,ru,rv,regular=False):
            mean=[sum(p[k] for p in ref)/len(ref) for k in range(3)]
            if regular:
                phase=atan2(ref[0][2]-mean[2],ref[0][0]-mean[0])
                orientation=sum(p[0]*q[2]-q[0]*p[2] for p,q in zip(ref,ref[1:]+ref[:1]))
                step=(1 if orientation>0 else -1)*tau/len(ref)
                return [(x+ru*cos(phase+i*step),y,z+rv*sin(phase+i*step)) for i in range(len(ref))]
            return [(x+ru*(p[0]-mean[0])/dist((p[0],p[2]),(mean[0],mean[2])),y,
                     z+rv*(p[2]-mean[2])/dist((p[0],p[2]),(mean[0],mean[2]))) for p in ref]
        magnified_caps=set()
        def lane(prefix,scale,negative):
            n=(24 if self.ga>=12 else 16) if negative else (40 if self.ga>=12 else 24)
            continuation=self.skin_ring([(25.10 if negative else 23.75,0,-.12 if negative else -.73,2.66*scale,1.84*scale),
                (25.95 if negative else 25.4,0,.39 if negative else .03,2.25*scale,1.52*scale),(27.1,0,1.1,1.62*scale,1.47*scale),
                (30,0,2.20,1.52*scale,1.35*scale),(32.20 if negative else 33.10,0,3.20,1.40*scale,1.30*scale)],n,.025)
            names=[self.loft(prefix+'_trachea',continuation,negative,False,2)]
            rings=split(continuation[0])
            for sign,j in [(-1,0),(1,1)]:
                r=rings[j]
                lungs=[(12.6,9.25,-5.0,1.35,1.6),(13.8,9.75,-4.6,3.75,4.20),(15.8,9.75,-4.6,4.14,4.40),
                    (18.6,8.30,-4.10,3.68,4.15),(20.7,5.70,-3.30,2.90,3.20),
                    (22.05,3.45,-2.30,2.15,2.17),(22.93,2.00,-1.45,1.57,1.55)]
                branches=[(14.38,9.70,-4.60,.77,.73),(16.0,9.65,-4.60,1.04,1.10),
                    (18.6,8.30,-4.10,1.05,1.15),(20.7,5.70,-3.30,1.03,1.11),
                    (22.3,3.48,-2.35,.98,.96),(23.2,1.86,-1.54,.63,.68),(24.18,.99,-.57,.47,.58)]
                if negative:
                    # Additional same-edge branch junctions within pulmonary tissue.
                    # The two native luminal daughters turn apart rostral/dorsally
                    # without penetrating the independently audited pulmonary wall.
                    p=[advance(r,y,sign*x,z,ru,rv) for y,x,z,ru,rv in branches[1:]]
                else:
                    p=[advance(r,y,sign*x,z,ru,rv) for y,x,z,ru,rv in lungs]
                name=prefix+'_bronchus_'+str(j)
                names.append(self.loft(name,p+[r],negative,False,2))
                def tip(profile,dy):
                    ctr=tuple(sum(v[k] for v in profile)/len(profile)+(dy if k==1 else 0.) for k in range(3))
                    return [ctr]*len(profile)
                ends=[([continuation[-1],tip(continuation[-1],.91 if negative else .98)],'_cranial')]
                if negative:
                    for daughter,half in enumerate(split_sideways(p[0])):
                        xx=sign*9.65+(-.91 if daughter==0 else .91)
                        bud=[advance(half,y,xx,z,ru,rv,regular=y<15 and self.ga!=14)
                             for y,z,ru,rv in [(14.47,-4.57,.47,.45),(15.22,-4.58,.52,.51)]]
                        child=name+'_daughter_'+str(daughter)
                        names.append(self.loft(child,bud+[half],True,False,1))
                        ends.append(([tip(bud[0],-.94),bud[0]],'_distal_'+str(daughter)))
                else:
                    ends.append(([tip(p[0],-.96),p[0]],'_distal'))
                for rings_,suffix in ends:
                    if suffix=='_cranial' and j:continue
                    tail=name+suffix
                    # Native realization coalesces duplicate apex vertices in
                    # 0.1 mm bins. Use an enlarged working chart for cap welding
                    # and return it by a positive similarity transform.
                    cap_point=lambda p:tuple(round(v,9) for v in self.point(p)) if self.ga in (9,15,16) else self.point(p)
                    scaled=[[times(cap_point(p),256.) for p in row] for row in rings_]
                    self.rows.append(a.loft(tail,scaled[::-1] if negative else scaled,False,1))
                    final=tail+'_merged'
                    self.rows.append(a.inv(final,'manifold.realize_instances','{instances:{prototype:'+tail+',points:[[0,0,0]]}}'))
                    names.append(final)
                    magnified_caps.add(final)
            return names
        parts=lane('outer_air',1.,False)+lane('inner_air',.51,True)
        native_part=lambda name:'{key:"'+name+'",mesh:'+name+(',scale:[0.00390625,0.00390625,0.00390625]' if name in magnified_caps else '')+'}'
        self.rows.append(a.inv('airway_tree','manifold.sweep_assembly_profile',
                     '{title:"tracheobronchial tree and pulmonary mesenchyme",parts:['+','.join(map(native_part,parts))+']}'))
        self.parts['airway_tree']=('airway_tree.mesh',COLORS['lung'],'airway')

    def build(self):
        self.body()
        self.neuro()
        self.serosa()
        self.viscera()
        self.kidneys()
        self.gut()
        self.pelvic()
        self.airway()
        self.bones()
        return self

def sweep(centres,radii,n,axis_hint=None):
    sections=[]
    for i,(centre,r) in enumerate(zip(centres,radii,strict=True)):
        axis=unit(minus(centres[min(i+1,len(centres)-1)],centres[max(0,i-1)]))
        hint=axis_hint or ((1,0,0) if abs(axis[0])<.91 else (0,0,1))
        u=unit(cross(axis,hint));v=cross(u,axis)
        sections.append([plus(centre,plus(times(u,r*cos(tau*j/n)),times(v,.91*r*sin(tau*j/n)))) for j in range(n)])
    return sections
