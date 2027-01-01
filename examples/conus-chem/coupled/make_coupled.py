"""make_coupled.py <weather case> <chemistry of make_chemistry.py> <out> [<name of the chemistry's grid run>]: the coupled document in the direct form.

The chemistry's states are the species. The transport is three operator models on `_var`, composed with the gases and with the
aerosol; the schemes are files named on those entries. No copies of species, no linking component."""
import copy,json,os,re,shutil,subprocess,sys
W,C,out=sys.argv[1:4]; GRID=sys.argv[4] if len(sys.argv)>4 else "mx_w_r15_grid"; here=os.path.dirname(os.path.abspath(__file__)); shutil.rmtree(out,ignore_errors=True); shutil.copytree(W,out); shutil.copytree(C,out+'/chem')
subprocess.run([sys.executable,here+'/make_transport.py',W,out+'/components/atmospheric_dynamics/wrf_arw_3d'],check=True,stdout=subprocess.DEVNULL)
c=out+'/couplings/'; subprocess.run([sys.executable,here+'/held_rain.py',c+'lib/eqweather_3d_cumulus_state.esm',c+'eqweather_real_cu_conus36.run.json'],check=True); L=lambda f:json.load(open(f)); w=L(c+'eqweather_real_cu_conus36.esm'); r=L(c+'eqweather_real_cu_conus36.run.json'); g=L(out+'/chem/couplings/'+GRID+'.esm'); gr=L(out+'/chem/couplings/'+GRID+'.named_abstol.run.json')
H='EqWeatherDryIdealSplit.'; Q='EqWeatherMoistScalars.'
new={'Geo':'WGeo','Sol':'WSol'}   # two weather components have the chemistry's names
def names(o):
    if isinstance(o,str): return new.get(o) or re.sub(r'^(Geo|Sol)\.',lambda m:new[m[1]]+'.',o)
    if isinstance(o,list): return [names(x) for x in o]
    if isinstance(o,dict): return {k if k in new else names(k):(names(v) if k not in('description','ref') else v) for k,v in o.items()}
    return o
w['models']={new.get(k,k):v for k,v in w['models'].items()}; w['coupling']=names(w['coupling']); r['operators']=names(r['operators']); r['schedule']=names(r['schedule'])
def path(p): return p if p.startswith('$') else os.path.normpath('../chem/couplings/'+p)
def mount(m):
    m=copy.deepcopy(m); m['ref']=path(m['ref'])
    for k in('operator_imports','expression_template_imports'):
        for i in m.get(k,[]): i['ref']=path(i['ref'])
    return {**m,'lift_over':['x','y']}
for k,v in g['models'].items(): assert k not in w['models'],k; w['models'][k]=mount(v)
w['reaction_systems']={k:mount(v) for k,v in g['reaction_systems'].items()}
for k,v in g['metaparameters'].items(): w['metaparameters'].setdefault(k,v)
for k,v in g['index_sets'].items():
    if k not in('west_east','south_north'): w['index_sets'].setdefault(k,v)
w['coupling']+=[{**e,**({'ref':path(e['ref'])} if 'ref' in e else {})} for e in copy.deepcopy(g['coupling'])]
edge=lambda a,b,t="param_to_var",d=None:{"type":"variable_map","from":a,"to":b,"transform":t,**({"description":d} if d else {})}
# ---- the transport
A='../components/atmospheric_dynamics/wrf_arw_3d/'; bind={k:k for k in('NX','NY','NLEV')}; m=w['models']; R='${ESD_ROOT}/grids/wrf_arw_c/rules/'
imp=lambda k,*more:copy.deepcopy(m[k]['operator_imports'])+[{"ref":R+x+'.esm',"bindings":bind} for x in more]
scheme={'SpeciesAdvection':imp('Qadv','wrf_div_x','wrf_div_y','wrf_diff_lev'),'SpeciesAdvectionLimited':imp('Qpd'),'SpeciesMixing':imp('Sqv')}
# Mounted once for the gases and once for the sections: composed with a second component, a mount that an earlier entry has
# merged into the first reaches no state, with no message (count_transported.py found it).
TARGET={'Gas':'CBMZColumn','Section':'Aerosol'}
for g_,target in TARGET.items():
    for k,f in(('SpeciesAdvection','species_advection'),('SpeciesAdvectionLimited','species_advection_limited'),('SpeciesMixing','species_mixing')):
        n=k.replace('Species',g_); m[n]={"ref":A+f+'.esm',"bindings":bind}
        src=lambda v:{'ww':'Vmf.ww','kh':'Lim.xkhh','rho':'Prep.rho','inside':Q+'int_m3'}.get(v,H+v)
        for v,x in next(iter(L(c+A+f+'.esm')['models'].values()))['variables'].items():
            if x['type']=='parameter' and v not in('dt','eps_pd','mixing_n') and not(k=='SpeciesMixing' and v in('M_n','dM_dt')): w['coupling'].append(edge(src(v),n+'.'+v))
        w['coupling'].append({"type":"operator_compose","systems":[target,n],"operator_imports":{n:scheme[k]},"description":f"{n} acts on every state of {target}."})
    w['coupling']+=[edge(g_+'Advection.'+v,g_+'Mixing.'+v) for v in('M_n','dM_dt')]+[edge(g_+'Mixing.hdiff',g_+'AdvectionLimited.mixing_n',d="NEEDS THE RULE: of each species, to the same species.")]
# ---- the weather the chemistry reads: the host's own fields; four are kept from the start of the step, as WRF-Chem does
E='EqAtmChemScm.'
w['coupling'].append(edge(H+'theta_p',E+'theta_m',{"op":"+","args":[H+'theta_p',300.0]}))
for b,a in {'qv':Q+'q_v','qc':Q+'q_c','qr':Q+'q_r','qi':Q+'q_i','qs':Q+'q_s','qg':Q+'q_g','phi_p':H+'ph','mu_p':H+'mu','mu_b':H+'mub','p_top':H+'ptop','alt_wrf':'Eos.alpha_d','gsw':'Rad.gsw','raincv':'CuSt.raincv','tsk':'Land.tsk'}.items(): w['coupling'].append(edge(a,E+b))
kept={'exch_h':('Pbl.K_h','m^2/s',['x','y','lev_nodes']),'rmol':('Sfc.rmol','1/m',['x','y']),'ust':('Sfc.ust','m/s',['x','y']),'znt':('Sfc.znt','m',['x','y'])}
K={'variables':{},'equations':[]}
for k,(a,u,s) in kept.items():
    K['variables'].update({k:{"type":"unknown","units":u,"shape":s,"default":0.0},k+'_now':{"type":"parameter","units":u,"shape":s,"default":0.0},k+'_start':{"type":"unknown","units":u,"shape":s}})
    K['equations']+=[{"lhs":{"op":"D","args":[k],"wrt":"t"},"rhs":0.0},{"lhs":k+'_start',"rhs":k+'_now'}]; w['coupling']+=[edge(a,'TurbulenceAtStart.'+k+'_now'),edge('TurbulenceAtStart.'+k,E+k)]
m['TurbulenceAtStart']=K
# ---- from outside: the species' start and edges, photolysis, human-made emissions; and the weather the chemistry reads in another form
subprocess.run([sys.executable,here+'/make_inputs.py',C,out+'/couplings/lib'],check=True,stdout=subprocess.DEVNULL); I=L(c+'lib/chemistry_input.names.json'); os.remove(c+'lib/chemistry_input.names.json')
F=json.load(open(here+'/files.json')); m['SpeciesBoundary']={"ref":"lib/species_boundary.esm","bindings":bind,"url_substitutions":{"species_start":F['species_start']}}
m['ChemistryInput']={"ref":"lib/chemistry_input.esm","bindings":bind,"url_substitutions":{k:F[k] for k in('photolysis','emissions')}}
m['SpeciesStart']={"variables":{},"equations":I['start']}
w['coupling']+=[edge(H+'u','SpeciesBoundary.u'),edge(H+'v','SpeciesBoundary.v')]+[edge(s,v[:-5]) for s,v in I['edges'].items()]
w['coupling']+=[edge('ChemistryInput.'+j,'CBMZColumn.'+j) for j in I['photolysis']]+[edge('ChemistryInput.'+e,k+'.'+e) for k in('Anthro','Aer') for e in I[k]]
w['coupling']+=[edge(a,b) for a,b in {'Land.rainbl':'ChemistryInput.rainbl','CuSt.raincv':'ChemistryInput.raincv','ChemistryInput.rainncv':E+'rainncv',H+'w':'ChemistryInput.w','ChemistryInput.w_below':E+'w',
  'LandIn.ivgtyp':'ChemistryInput.land_use','ChemistryInput.land_use':'CBMZColumn.lu','ChemistryInput.wesely_class':'CBMZColumn.iland','RadIn.julian0':'ChemistryInput.julian','ChemistryInput.day_of_year':'CBMZColumn.julday',
  'WeselyVd.aer_res':'AerChem.aer_res','Init.znw':'Geo.eta_w_in',H+'phb':'Geo.phi_b_in','Init.pb':'Geo.p_b_in','Init.alb':'Geo.alpha_b_in','RadIn.c1h_xyz':'Geo.c1h','RadIn.c2h_xyz':'Geo.c2h'}.items()]
for x in m.values():      # the reference is in double precision: so are its input files
    for k,u in x.get('url_substitutions',{}).items(): x['url_substitutions'][k]=u.replace('/real-144km/','/real-144km-double/')
json.dump(w,open(c+'coupled.esm','w'),indent=1)
# ---- the run: solve_em with the species in its Runge-Kutta stages, then chem_driver
r.pop('output',None); r.update(esm_integrator='0.2.0',lifts='recorded',model='coupled.esm'); r['axes']['faces'].update(gr['axes'].get('faces',{})); r['inline']=sorted(set(r.get('inline',[]))|set(gr.get('inline',[])))
ren={k:'chem_'+k for k in set(r['operators'])&set(gr['operators'])}
def rn(o,key=None):
    if isinstance(o,list): return [rn(x,key) for x in o]
    if isinstance(o,dict): return {k:rn(v,k) for k,v in o.items()}
    return ren.get(o,o) if isinstance(o,str) and key in('leaf','map','solve','frozen') else o
O=r['operators']; O.update({ren.get(k,k):v for k,v in gr['operators'].items()})
G=list(TARGET)
# A term belongs to one operator, so the mixing is its own and is advanced beside the unlimited and the limited transport.
for n,x in(('species','Advection'),('species_limited','AdvectionLimited'),('species_mixing','Mixing')): O[n]={"select":{"components":[g_+x for g_ in G]},"bind_dt":{g_+x+'.dt':'node' for g_ in G}}
O['turbulence_at_start']={"map":{'TurbulenceAtStart.'+k:'TurbulenceAtStart.'+k+'_start' for k in kept}}
q=r['schedule']['sequence']; s=next(x['split_explicit'] for x in q if 'split_explicit' in x)
s['scalar']=(s['scalar'] if isinstance(s['scalar'],list) else [s['scalar']])+['species','species_mixing']; s['scalar_last']=s['scalar_last']+['species_limited','species_mixing']
s['step_start']+=[g_+x for g_ in G for x in('Advection.q_n','Advection.M_n','AdvectionLimited.q_n','AdvectionLimited.M_n','Mixing.hdiff')]
i=next(i for i,x in enumerate(q) if x.get('map')=='pbl_capture'); q.insert(i+1,{"map":"turbulence_at_start"}); O['species_edges']={"map":I['edges']}; q.insert(next(i for i,x in enumerate(q) if 'split_explicit' in x),{"map":"species_edges"}); q.append({"id":"chemistry","sequence":rn(gr['schedule']['sequence'])})
json.dump(r,open(c+'coupled.run.json','w'),indent=1)
print(len(m)+len(w['reaction_systems']),'components;',len(O),'operators;',sum(len(v.get('equations',[])) for v in m.values()),'equations written in the coupled document')
