# the questions of our experiments: published rules with their signs as printed (LIMITS_MAT.csv), controls, and conjunctions of a designer. Fixed before the runs they are used in.
import random
from mkquery import POOL40
OMEGA=[('omega','>=1.1'),('delta',None,'<=6.6')]                                      # T1 Yang and Zhang 2012
WINDOW=[('hmix','>-11.6','<3.2'),('delta',None,'<6.6')]                                # T2 Guo et al. 2013
LAMBDA=[('lambda','>0.96',None)]                                                       # T4 Singh et al. 2014
GAMMA=[('gamma',None,'<1.175')]                                                        # T5 Wang et al. 2015
BCC=[('mean','vec',None,'<6.87')]; FCC=[('mean','vec','>=8',None)]                     # T3 Guo et al. 2011
HIGHS=[('entropy','>1.5')]; SIZE=[('delta',None,'<6.5')]; MISFIT=[('delta',None,'<=6.6')]; ENTHALPY=[('hmix','>-11.6','<3.2')]
GLASS=[('delta','>=9',None),('hmix','>=-49','<=-5.5'),('entropy',7/8.314462618)]       # Q12
RULES={'omega rule':OMEGA,'enthalpy window':WINDOW,'Lambda rule':LAMBDA,'packing rule':GAMMA,'glass region':GLASS,'Omega and bcc':OMEGA+BCC,'Omega and fcc':OMEGA+FCC}
CONTROLS={'fcc rule':FCC,'bcc rule':BCC,'high entropy':HIGHS,'density <= 6.5':[('density',None,'<=6.5')]}   # separable: solved in the literature
SINGLE={'mismatch only':MISFIT,'enthalpy only':ENTHALPY}                               # one limit that is not separable
# the question that runs through the manuscript: a solid solution that melts high, weighs little and does not hang on a few suppliers. Only the supply limit is ours.
RUNNING=OMEGA+BCC+[('density',None,'<9'),('mean','tm','>=2273',None),('hhi','<=4500')]
DESIGN={'running question':RUNNING,
 'light fcc':OMEGA+FCC+[('density',None,'<=7'),('entropy','>=1.35'),('hmix','>=-15','<=5')],
 'light bcc':[('entropy','>=1.35'),('delta',None,'<6.6'),('rstd','chi',None,'<10'),('hmix','>=-15','<=5'),('omega','>=1.1'),('density',None,'<=6.5'),('mean','vec',None,'<6.87'),('mean','tm','>=1800',None)],
 'narrow refractory':[('mean','vec','>=4.3','<=4.6'),('mean','tm','>=2300',None),('density',None,'<=8'),('delta',None,'<=5'),('hmix','>=-5','<=5'),('std','chi',None,'<=0.2'),('entropy','>=1.35')],
 'all four rules':OMEGA+WINDOW[:1]+LAMBDA+GAMMA}
ALL={**RULES,**SINGLE,**CONTROLS,**DESIGN}
_perm=POOL40[:]; random.Random(2026).shuffle(_perm)
def pool(E): return sorted(_perm[:E],key=POOL40.index)
LIBS={'G20':(14,5,20),'G50':(14,5,50),'G100':(14,5,100),'P23':(23,5,20),'P40':(40,5,20),'B50':(40,5,50),'B100':(40,5,100)}
SIDE={20:4,50:8,100:16}

# second class: fluorite oxides with several cations on one site; radii for eight neighbours (Shannon table shipped with SMACT 4.0.2), one charge per cation
OXIDE='Ce4 Zr4 Hf4 Ti4 Sn4 Pr3 La3 Nd3 Sm3 Eu3 Gd3 Tb3 Dy3 Ho3 Y3 Er3 Tm3 Yb3 Lu3 Sc3 In3 Bi3 Ca2 Mg2 Sr2'.split()
def oxide_props():
    import csv,os
    t={(r['ion'],int(r['charge'])):float(r['ionic_radius']) for r in csv.DictReader(open(os.path.join(os.environ['MAT_TABLES'],'shannon_radii.csv'))) if r['coordination'].startswith('8')}
    return {'r8':([t[(x[:-1],int(x[-1]))] for x in OXIDE],1000),'charge':([int(x[-1]) for x in OXIDE],1)}
OXIDEQ={'fluorite rule':[('std','r8','>0.095',None),('entropy','>=1.5')],                                 # T12 Spiridigliozzi et al. 2021
 'fluorite rule, charge >= 3.5':[('std','r8','>0.095',None),('entropy','>=1.5'),('mean','charge','>=3.5',None)],
 'fluorite spread only':[('std','r8','>0.095',None)]}
# rules that sort alloys into solid solution or not (and the two electron-count rules): counted alone and in pairs on one library
PAIRS={'Omega':OMEGA,'enthalpy window':WINDOW,'Lambda':LAMBDA,'packing':GAMMA,'size 6.5':SIZE,'high entropy':HIGHS,'fcc':FCC,'bcc':BCC,'packing and enthalpy':GAMMA+[('hmix','>=-11.6','<=3.2')]} # the last one: the rule of Wang et al. 2015 as Chen et al. 2023 read it (ratio with an enthalpy window)
PAIRTERM=['omega rule','enthalpy window','glass region','Omega and bcc','Omega and fcc','running question','light fcc','light bcc','narrow refractory','all four rules']
LIBS.update({'M50':(23,5,50),'M100':(23,5,100),'G200':(14,5,200),'W100':(62,5,100),'S50':(40,6,50),'O100':(25,5,100)}); SIDE[200]=32
METALS62='Li Be Na Mg Al Si K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge Rb Sr Y Zr Nb Mo Ru Rh Pd Ag Cd In Sn Sb Cs Ba La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi'.split()

# the published store of Huang et al., Nature Communications 2026: six of these 15 metals, each from 5 to 35 at.% in steps of 1
H15='Fe Ni Mn Al Cr Cu Co Mo Ti Nb Ta W V Zr Hf'.split()
SOLID=OMEGA
HUANGQ={'solid solution':SOLID,'solid solution, bcc':SOLID+BCC,'solid solution, mixed':SOLID+[('mean','vec','>=6.87','<8')],'solid solution, fcc':SOLID+FCC,'running question':RUNNING}
LIBS.update({'F4':(40,4,100),'H6':(15,6,100),'H7':(15,7,100),'H8':(15,8,100)}); LIMITED={'H6','H7','H8'}
LIBS.update({'F23':(23,4,100)})

# questions that nobody chose: two to five families of published limits (LIMITS_MAT.csv), one limit per family, drawn by a program (list and program proposed by the design referee the design review)
_R=8.314462618
FAMILIES={'omega':[('omega','>=1.1')],'mismatch':[('delta',None,'<=6.6'),('delta',None,'<=8.5'),('delta','>=9',None)],
 'enthalpy':[('hmix','>=-22','<=7'),('hmix','>=-15','<=5'),('hmix','>-11.6','<3.2'),('hmix','>=-49','<=-5.5')],'entropy':[('entropy',11/_R),('entropy','>=1.35'),('entropy','>1.5'),('entropy',7/_R)],
 'electron count':[('mean','vec','>=8',None),('mean','vec',None,'<6.87')],'electronegativity':[('std','chi',None,'<=0.15'),('rstd','chi',None,'<=10')],
 'density':[('density',None,'<=6.5'),('density',None,'<=9'),('density',None,'<=10')],'melting temperature':[('mean','tm','>=2273',None)]}
def drawn(seed,n):
    rng=random.Random(seed);out=[];seen=set()
    while len(out)<n:
        k=rng.choice([2,3,4,5]);fam=rng.sample(sorted(FAMILIES),k);c=[rng.choice(FAMILIES[f]) for f in fam];key=tuple(sorted(map(str,c)))
        if key not in seen: seen.add(key);out.append(c)
    return out
# answers that hold for every table of radii and pair enthalpies within these errors (pm, kJ/mol), and answers that hold for at least one such table
TABLES=[('all',1,2),('some',1,2),('all',2,5),('some',2,5),('all',6,5),('some',6,5)] # 6 pm: the precision that Miracle et al. 2010 state for their radii (Section 2.1: +-6 pm)
TABLEQ=['omega rule','enthalpy window','Omega and bcc','Omega and fcc','running question','light fcc','light bcc','narrow refractory','glass region']
