"""make_chemistry.py <chemistry case, grid form> <out> [<name of its grid run, default mx_w_r15_grid>]: the same column, written for a transport that acts on its states.

1. The gases are mixing ratios (ppmv, WRF-Chem's own unit), not molecules/cm3. Only the gas-phase mechanism needs number
   densities, so the conversion is in its rates (one factor `conv` for a reaction of two species) and in the ten peroxy pools.
2. Every state that WRF does not transport is in a component of its own: O1D and O3P in the mechanism, the ten held peroxy
   pools in PeroxyHeld, six held aerosol states in AerosolHeld. A transport composed with a component carries all its states."""
import copy,json,re,shutil,sys
C,O=sys.argv[1:3]; GRID=(sys.argv+["mx_w_r15_grid"])[3] if len(sys.argv)>3 else "mx_w_r15_grid"; shutil.rmtree(O,ignore_errors=True); shutil.copytree(C,O); c=O+'/couplings/'
L=lambda f:json.load(open(f))
def W(d,f): json.dump(d,open(f,'w'),indent=1)
CONV={'conv','cbmz_conv','CBMZColumn.conv'}
def isconv(e): return e in CONV if isinstance(e,str) else isinstance(e,dict) and e.get('op')=='index' and isinstance(e['args'][0],str) and e['args'][0] in CONV
n=[0]
def ppmv(u): return re.sub(r'molec/cm\^3|molec/\(cm\^3\*s\)','ppmv',u) if '*ppmv' not in u and '(cm^3*s)' not in u else u.replace('molec/(cm^3*s)','ppmv/s')
def drop(e):
    "x*conv -> x, x/conv -> x"
    if isinstance(e,list): return [drop(x) for x in e]
    if not isinstance(e,dict): return e
    e={k:drop(v) for k,v in e.items()}
    if e.get('op')=='*' and any(map(isconv,e['args'])):
        a=[x for x in e['args'] if not isconv(x)]; n[0]+=1; return a[0] if len(a)==1 else {**e,'args':a}
    if e.get('op')=='/' and isconv(e['args'][1]): n[0]+=1; return e['args'][0]
    return e
# ---- the gas column
f=c+'cbmz_column.esm'; d=L(f); m=d['models']['CBMZColumn']; V=m['variables']
gas=[e['lhs']['args'][0] for e in m['equations'] if isinstance(e['lhs'],dict) and e['lhs'].get('op')=='D' and not e['lhs']['args'][0].endswith('_call')]
call=[v for v in V if v.endswith('_call')]; short=['O1D','O3P']
keep=[]
for e in m['equations']:
    l=e['lhs'] if isinstance(e['lhs'],str) else e['lhs']['args'][0]
    if l in short or l in call: continue
    if l not in('conv','n_air') and not l.endswith('_now'): e=drop(e)
    if l.endswith('_now'):            # molecules/cm3, what the rate coefficients are made of
        x=e['rhs']['expr']; e['rhs']['expr']={"op":"*","args":[x,{"op":"index","args":["conv",*x['args'][1:]]}]}
    keep.append(e)
m['equations']=keep; conv=L(f)['models']['CBMZColumn']
held={"variables":{v:V.pop(v) for v in call},"equations":[{"lhs":{"op":"D","args":[v],"wrt":"t"},"rhs":0.0} for v in call]}
for v in short: V.pop(v,None); V.pop('d'+v+'_dt',None)
for v,x in V.items():
    if v not in('H2O','M_fix','n_air') and not v.endswith('_now'): x['units']=ppmv(x.get('units',''))
m['equations']=[e for e in m['equations'] if not(isinstance(e['lhs'],str) and e['lhs'] in('dO1D_dt','dO3P_dt'))]
# the gas solver's absolute tolerance is WRF-Chem's, 1 molecule/cm3: as a mixing ratio it differs by level
V['one_molecule_per_cm3']={"type":"parameter","units":"molec/cm^3","default":1.0,"description":"One molecule per cm3, KPP's absolute tolerance for every gas in WRF-Chem."}
V['one_molecule']={"type":"unknown","units":"ppmv","shape":["lev"],"description":"The mixing ratio of one molecule per cm3 at each level."}
m['equations'].append({"lhs":"one_molecule","rhs":{"op":"/","args":["one_molecule_per_cm3","conv"]}})
W(d,f); print('factors of conv removed in the gas column',n[0]); n[0]=0
# the states' declared defaults are the reference column's number densities: as mixing ratios, by that column's own air
ALT=L(c+'eqatmchem_scm.esm')['models']['EqAtmChemScm']['variables']['alt_wrf']['default']; MOLEC=[6.02214076e23/28.966e-3*1e-6*1e-6/a for a in ALT]
def scaled(x,k=None):
    if isinstance(x,list): return [y/m_ for y,m_ in zip(x,MOLEC)]
    return x/MOLEC[0]
d=L(f)
for v in gas:
    if v in V: d['models']['CBMZColumn']['variables'][v]['default']=scaled(V[v]['default'])
W(d,f)
def noshort(x):
    x=copy.deepcopy(x)
    if 'translate' in x: x['translate']={a:b for a,b in x['translate'].items() if a.split('.')[-1] not in short}
    return x
def fixlist(l,name):
    out=[]
    for x in l:
        s=json.dumps(x)
        x=noshort(x)
        if x['type']=='couple' or isinstance(x.get('transform'),dict): x=drop(x)
        if x['type']=='variable_map' and x['from'].startswith('CBMZColumn.') and x['from'].split('.')[1] in call: x['from']=x['from'].replace('CBMZColumn','PeroxyHeld')
        out.append(x)
    return out
f=c+'lib/cbmz_column_processes.esm'; d=L(f); d['coupling']=fixlist(d['coupling'],f); d['coupling_roles']['PeroxyHeld']=copy.deepcopy(d['coupling_roles']['CBMZColumn'])
d['coupling']+=[{"type":"variable_map","from":"CBMZColumn.conv","to":k+".conv","transform":"param_to_var","lifting":"pointwise"} for k in("CBMZ","CBMZRateConstants")]; W(d,f)
print(json.dumps(d['coupling_roles']['CBMZColumn'])[:300])
# ---- the mechanism: rates per mixing ratio
f=O+'/components/gaschem/cbmz/cbmz.esm'; d=L(f); S=d['reaction_systems']['CBMZ']; K={k for k,v in S['species'].items() if v.get('constant')}; q=0
S['parameters']['conv']={"units":"molec/(cm^3*ppmv)","default":1.0,"description":"Number density of one ppmv of the layer."}
for r in S['reactions']:
    o=sum(x.get('stoichiometry',1) for x in r['substrates'] or [] if x['species'] not in K)
    if o>1: r['rate']={"op":"*","args":[r['rate']]+['conv']*(o-1)}; q+=1
for k,v in S['species'].items():
    if k not in('M','H2O'): v['units']='ppmv'; v['default']=scaled(v['default'])
W(d,f); print('reactions of two species',q)
f=O+'/components/gaschem/cbmz/cbmz_peroxy_pool.esm'; d=L(f)
pool=[]
for x in d['coupling']:
    if x['type']=='variable_map' and x['from'].startswith('Mech.'): x['to']=x['to'].replace('.c_','.x_'); pool.append(x['to'].split('.')[1])
W(d,f)
f=O+'/components/gaschem/cbmz/cbmz_rate_constants.esm'; d=L(f); m=next(iter(d['models'].values()))
# wanted: the edge's own transform, {"*": [Mech.CH3O2, Mech.conv]}; the planner refuses it, so ten equations here
m['variables']['conv']={"type":"parameter","units":"molec/(cm^3*ppmv)","default":1.0,"description":"Number density of one ppmv of the layer."}
for x in pool:
    c_='c'+x[1:]; m['variables'][x]={**m['variables'][c_],'units':'ppmv'}; m['variables'][c_]={"type":"unknown","units":"molec/cm^3","description":m['variables'][c_].get('description','')}
    m['equations'].append({"lhs":c_,"rhs":{"op":"*","args":[x,"conv"]}})
W(d,f)
# ---- the join and the aerosol
for f,k in((c+'chem170_column.esm','Join'),(c+'aerosol_own.esm','Aerosol')):
    d=L(f); m=d['models'][k]
    m['equations']=[drop(e) for e in m['equations']]
    for v,x in m['variables'].items():
        x['units']=ppmv(x.get('units',''))
    if k=='Aerosol':
        for v in m['variables']:
            if re.fullmatch('(x_|)(hno3|hcl|nh3)(_conformed|_seeded|_formed|)',v): m['variables'][v]['units']='ppmv'
        U=['phase_solid_sub','phase_path_held','phase_jhyst_stored','phase_mix_sub','r_solid','dp_wet_call']; A={'variables':{u:copy.deepcopy(m['variables'][u]) for u in U},'equations':[]}; new=[]
        for e in m['equations']:
            l=e['lhs']['args'][0] if isinstance(e['lhs'],dict) and e['lhs'].get('op')=='D' else None
            if l in U: A['equations'].append(e)
            else: new.append(e)
        m['equations']=new; A['variables']['dr_solid']={**{a:b for a,b in m['variables']['dr_solid'].items() if a!='default'},'type':'parameter','default':0.0}
        for u in U: m['variables'][u]={'type':'parameter','units':m['variables'][u].get('units','1'),'shape':m['variables'][u]['shape'],'default':0.0}
        mp={a:b for a,b in d.get('metaparameters',{}).items()}; ix=d.get('index_sets',{})
    W(d,f)
print('in the join and the aerosol',n[0])
W({'esm':'2.4.0','metadata':{'name':'aerosol_held','description':'What the gas-particle step holds between its sub-steps. WRF does not transport it.'},'metaparameters':mp,'index_sets':ix,'models':{'AerosolHeld':A}},c+'aerosol_held.esm')
g=L(c+'cbmz_column.esm'); ps={'NLEV':L(O+'/couplings/'+GRID+'.esm')['metaparameters']['NLEV']}
W({'esm':'2.4.0','metadata':{'name':'peroxy_held','description':'The peroxy radicals at the start of the gas-phase call, in molecules/cm3. WRF does not transport them.'},'metaparameters':ps,'index_sets':{'lev':L(O+'/couplings/'+GRID+'.esm')['index_sets']['lev']},'models':{'PeroxyHeld':held}},c+'peroxy_held.esm')
# ---- the column's document and run
f=c+GRID+'.esm'; d=L(f); G=d['models']; lift=G['Aerosol']['lift_over']
G['AerosolHeld']={**{k:v for k,v in G['Aerosol'].items() if k!='model'},'ref':'./aerosol_held.esm'}; G['PeroxyHeld']={'ref':'./peroxy_held.esm','lift_over':lift}
d['coupling']=fixlist(d['coupling'],f)
for x in d['coupling']:
    if x['type']=='coupling_import' and x['ref'].endswith('cbmz_column_processes.esm'): x['bind']['PeroxyHeld']='PeroxyHeld'
    if x.get('from','').split('.')[-1] in U and x['from'].startswith('Aerosol.'): x['from']=x['from'].replace('Aerosol','AerosolHeld')
e=lambda a,b:{"type":"variable_map","from":a,"to":b,"transform":"param_to_var"}
d['coupling']+=[e('AerosolHeld.'+u,'Aerosol.'+u) for u in U]+[e('Aerosol.dr_solid','AerosolHeld.dr_solid')]
W(d,f)
f=c+GRID+'.run.json'; s=open(f).read()
for u in U: s=s.replace(f'"Aerosol.{u}"',f'"AerosolHeld.{u}"')
s=re.sub(r'"CBMZColumn\.(\w+_call)"',r'"PeroxyHeld.\1"',s); r=json.loads(s)
def tol(o,new):               # a number for today's runtime (1 molecule/cm3 at a surface density), or the model's own value
    if isinstance(o,dict):
        for k,v in o.items():
            if k=='abstol' and v==1.0: o[k]=new
            else: tol(v,new)
    elif isinstance(o,list): [tol(v,new) for v in o]
q=copy.deepcopy(r); tol(r,1/2.4e13); W(r,f)
tol(q,'CBMZColumn.one_molecule'); W(q,f.replace('.run.json','.named_abstol.run.json'))   # waits for EarthSciML/EarthSciIntegrator#483
