"""make_inputs.py <chemistry case> <out>: what the coupled document takes from WRF-Chem's run, as components of its own.

  couplings/lib/species_boundary.esm   each species' start, and its value in the outermost cells, from species_start.nc
  couplings/lib/chemistry_input.esm    photolysis rates (photolysis.nc, one record per step) and human-made emissions
                                       (emissions.nc, one per hour), and the weather in the form the chemistry reads
write_files.py writes the three NetCDF files. The equations name no cell: where a value comes from inside the domain, the
operator `inward` says which cell that is."""
import json,os,sys
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,here); import species
CASE,O=sys.argv[1:3]; op=lambda o,*a:{"op":o,"args":list(a)}; L=lambda f:json.load(open(f))
X3=['x','y','lev']; SETS={'x':'NX','y':'NY','lev':'NLEV','bin':8,'comp':10}
def doc(name,what,model,sources,ops=None):
    sizes={k:{"kind":"interval","size":v} for k,v in SETS.items()}
    sizes.update(x_stag={"kind":"interval","size":op('+','NX',1)},y_stag={"kind":"interval","size":op('+','NY',1)},lev_nodes={"kind":"interval","size":op('+','NLEV',1)})
    used={a for v in model['variables'].values() for a in v.get('shape',[])}|set(X3)
    return {"esm":"2.4.0","metadata":{"name":name,"description":what},"domain":{"temporal":{"reference_time":"2012-06-25T00:00:00Z"}},
      "metaparameters":{k:{"type":"integer","default":n} for k,n in (('NX',31),('NY',21),('NLEV',40))},"index_sets":{k:v for k,v in sizes.items() if k in used},
      "data_sources":sources,"models":{name:{**({"operators":ops} if ops else {}),**model}}}
def source(var,frequency,records,period='PT12H'): return {"kind":"grid","source":{"url_template":"{%s}"%var},"temporal":{"start":"2012-06-25T00:00:00Z","end":"2012-06-25T%s:00:00Z"%period[2:4].rstrip("H").zfill(2),"file_period":period,"frequency":frequency,"records_per_file":records,"time_variable":"Time"},"metadata":{"esio_format":"netcdf"}}
data=lambda s,v,u,shape,d=1.0:{"type":"parameter","units":u,"shape":shape,"default":d,"update":{"kind":"data","source":s,"from":{"file_variable":v}}}
# ---- the species
gas=L(CASE+'/couplings/cbmz_column.esm')['models']['CBMZColumn']['variables']; sec=L(CASE+'/couplings/aerosol_own.esm')['models']['Aerosol']['variables']
V={"u":{"type":"parameter","units":"m/s","shape":["x_stag","y","lev"],"default":0.0,"description":"West-east wind on the cells' faces."},
   "v":{"type":"parameter","units":"m/s","shape":["x","y_stag","lev"],"default":0.0,"description":"South-north wind on the cells' faces."},
   "outermost":{"type":"unknown","units":"1","shape":["x","y"],"description":"1 in the outermost cells."},
   "outward":{"type":"unknown","units":"m/s","shape":X3,"description":"The wind out of the domain through an outermost cell's outer face."}}
idx=lambda v,*a:op('index',v,*a); eq=lambda a,b:op('==',a,b); neg=lambda a:op('*',-1.0,a)
R={"i":{"from":"x"},"j":{"from":"y"},"k":{"from":"lev"}}
faq=lambda e,out=('i','j','k'):{"op":"faq","output_idx":list(out),"args":[],"ranges":{k:R[k] for k in out},"expr":e}
E=[{"lhs":"outermost","rhs":faq(op('ifelse',op('or',eq('i',1),eq('i','NX'),eq('j',1),eq('j','NY')),1.0,0.0),('i','j'))},
   {"lhs":"outward","rhs":faq(op('ifelse',eq('j',1),neg(idx('v','i',1,'k')),op('ifelse',eq('j','NY'),idx('v','i',op('+','NY',1),'k'),
        op('ifelse',eq('i',1),neg(idx('u',1,'j','k')),op('ifelse',eq('i','NX'),idx('u',op('+','NX',1),'j','k'),0.0)))))}]
clamp=lambda i,n:op('max',2,op('min',i,op('-',n,1)))
OPS={}
for name,axes in (('inward',[]),('inward_bin',['b']),('inward_comp',['b','c'])):
    r={**R,**{a:{"from":{'b':'bin','c':'comp'}[a]} for a in axes}}
    OPS[name]={"params":["q"],"description":"The value one cell in from an outermost cell, and the cell's own elsewhere.",
      "body":{"op":"faq","output_idx":['i','j','k']+axes,"args":["q"],"ranges":r,"expr":idx('q',clamp('i','NX'),clamp('j','NY'),'k',*axes)}}
def flat(x):
    while isinstance(x,list): x=x[0]
    return x if x and x>0 else 1e-10
edges={}; start=[]; items=[(s,gas[s.split('.')[1]],X3,'inward') for s in species.GASES]+[(s,sec[s.split('.')[1]],X3+sec[s.split('.')[1]]['shape'][1:],{1:'inward_bin',2:'inward_comp'}[len(sec[s.split('.')[1]]['shape'])-1]) for s in species.SECTIONS if s.split('.')[1] in sec]
for s,v,shape,to in items:
    n=s.split('.')[1]; u=v.get('units','1'); d0=flat(v['default'])   # the planner's checks sample around the default: the size of the thing, not 0
    V[n]={"type":"parameter","units":u,"shape":shape,"default":0.0,"description":f"{s} now."}; V[n+'_start']={**data('SPECIES',n,u,shape,d0),"description":f"{s} at the start of WRF-Chem's run."}
    V[n+'_inflow']={**data('SPECIES',n+'_inflow',u,shape,d0),"description":f"{s} of the air that enters: WRF-Chem's fixed profile at the heights of the run's start."}
    V[n+'_edge']={"type":"unknown","units":u,"shape":shape}
    start.append({"lhs":op('ic',s),"rhs":'SpeciesBoundary.'+n+'_start'})
    E.append({"lhs":n+'_edge',"rhs":op('ifelse',op('>','outermost',0.0),op('ifelse',op('>','outward',0.0),{"op":"apply_operator","args":[],"name":to,"bindings":{"q":n}},n+'_inflow'),n)}); edges[s]='SpeciesBoundary.'+n+'_edge'
os.makedirs(O,exist_ok=True); W=lambda d,f:json.dump(d,open(O+'/'+f,'w'),indent=1)
W(doc('SpeciesBoundary',"What WRF-Chem gives the transported species from outside. They start from its initial fields. In the outermost cells they take its fixed inflow profile where the wind blows in and the value of the next cell inward where it blows out (flow_dep_bdy_chem). WRF-Chem reads the profile at the moment's heights, here at those of the start.",{"variables":V,"equations":E},{"SPECIES":source('species_start','PT12H',1)},OPS),'species_boundary.esm')
# ---- photolysis, emissions, and the weather in the form the chemistry reads
J=['j_o31d','j_o33p','j_no2','j_no3o','j_hno2','j_hno3','j_hno4','j_h2o2','j_ch2or','j_ch2om']
first=lambda m:next(iter(L(CASE+m)['models'].values()))['variables']
an,ae=first('/components/emissions/wrf_chem/cbmz_anthropogenic.esm'),first('/components/emissions/wrf_chem/mosaic_anthropogenic.esm')
P=lambda u,s,t:{"type":"parameter","units":u,**({"shape":s} if s else {}),"default":0.0,"description":t}
U=lambda u,s,t:{"type":"unknown","units":u,"shape":s,"description":t}
V={**{j:{**data('PHOTOLYSIS',j,'1/s',X3,1e-3),"description":"Photolysis rate of WRF-Chem's run (Madronich), held over a step."} for j in J},
   **{k:{**data('EMISSIONS',k,v['units'],['x','y']),"description":"Human-made emission into the lowest layer, held over an hour."} for d in(an,ae) for k,v in d.items() if k.startswith('E_') and k!='E_par'},
   "rainbl":P('mm',['x','y'],"Rain since the land surface last read it: this step's, large-scale and convective."),"raincv":P('mm',['x','y'],"This step's convective rain."),"rainncv":U('mm',['x','y'],"This step's large-scale rain."),
   "w":P('m/s',['x','y','lev_nodes'],"Vertical wind on the levels between the layers."),"w_below":U('m/s',X3,"Vertical wind at the bottom of each layer."),
   "land_use":P('1',['x','y'],"USGS land-use category."),"wesely_class":U('1',['x','y'],"Wesely's land-use class of the category (wesely_driver)."),
   "julian":P('day',None,"WRF's julian at the start of the run: days since the start of the year."),"day_of_year":{"type":"unknown","units":"day","description":"The day of the year as WRF passes it to its chemistry, counted from 0 (chem_driver.F: ijulian = ifix(julian))."}}
USGS=[14,13,12,11,15,8,9,10,10,7,17,4,1,5,24,19,16,21,22,23]
OPS={"below":{"params":["f"],"description":"A field on the levels between the layers, at the bottom of each layer.","body":faq(idx('f','i','j','k'))}}
n=1; table=float(USGS[-1])
for n in range(len(USGS)-1,0,-1): table=op('ifelse',eq('land_use',float(n)),float(USGS[n-1]),table)
E=[{"lhs":"rainncv","rhs":op('max',op('-','rainbl','raincv'),0.0)},{"lhs":"w_below","rhs":{"op":"apply_operator","args":[],"name":"below","bindings":{"f":"w"}}},
   {"lhs":"wesely_class","rhs":table},{"lhs":"day_of_year","rhs":op('floor','julian')}]
W(doc('ChemistryInput',"What the chemistry takes from WRF-Chem's files (photolysis rates, human-made emissions) and from the weather in another form.",{"variables":V,"equations":E},{"PHOTOLYSIS":source('photolysis','PT10M',36,'PT6H'),"EMISSIONS":source('emissions','PT1H',12)},OPS),'chemistry_input.esm')
json.dump({"edges":edges,"start":start,"photolysis":J,"Anthro":[k for k in an if k.startswith('E_') and k!='E_par'],"Aer":[k for k in ae if k.startswith('E_')]},open(O+'/chemistry_input.names.json','w'))
print(len(items),'states started and given at the edge;',len(J),'photolysis rates;',len([k for k in V if k.startswith('E_')]),'emissions')
