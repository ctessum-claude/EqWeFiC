"""make_transport.py <weather case> <out dir>: WRF's scalar transport, written on `_var`, for any mixing ratio it is composed with.

From WRF's own scalar components (their fluxes, limiter and diffusion unchanged), the scalar is `_var`; what is new is the last
equation. WRF steps the mass of a species, Q = M q. For the mixing ratio itself, over a stage of length dt from q_n and M_n,
    dq/dt = ( tendency of Q - q_n dM/dt ) / ( M_n + dt dM/dt ),
which gives the q of WRF's Q exactly (same arithmetic up to rounding), with dM/dt the divergence of the same averaged mass fluxes.
NEEDS THE RULE of esm-spec 6.4: every intermediate that reads `_var` exists once per matched state."""
import copy,json,os,sys
import unindex
W,O=sys.argv[1:]; os.makedirs(O,exist_ok=True); A=W+'/components/atmospheric_dynamics/wrf_arw_3d/'
op=lambda o,*a:{"op":o,"args":list(a)}; d_=lambda x,w:{"op":"partial","args":[x],"wrt":w}
X=['x','y','lev']; U=lambda s=X:{"type":"unknown","shape":s}; P=lambda s,v=0.0:{"type":"parameter",**({"shape":s} if s else {}),"default":v}
def closed(e):
    "the open-boundary flags are 0 in this case (specified boundaries); which boundary holds is the scheme's business"
    if isinstance(e,list): return [closed(x) for x in e]
    if not isinstance(e,dict): return e
    if e.get('op')=='ifelse' and any(x.startswith('open_') for x in unindex.o_syms(e['args'][0])): return closed(e['args'][2])
    return {k:closed(v) for k,v in e.items()}
SCHEME={'rdx','rdy','rdn','rdnw','fnm','fnp','cf1','cf2','cf3','cfn','cfn1'}   # read by the schemes, not by these equations: the format wants them declared here
def prune(m):
    "leave out what the right-hand sides of the states no longer read"
    E={e['lhs']:e for e in m['equations'] if isinstance(e['lhs'],str)}; want={x for e in m['equations'] if not isinstance(e['lhs'],str) for x in unindex.o_syms(e['rhs'])}; used=set()
    while want:
        x=want.pop(); used.add(x)
        if x in E: want|=unindex.o_syms(E[x]['rhs'])-used
    m['equations']=[e for e in m['equations'] if not isinstance(e['lhs'],str) or e['lhs'] in used]; m['variables']={k:v for k,v in m['variables'].items() if k in used or k in SCHEME}
def load(f,q):
    d=json.load(open(A+f)); (n,m),=d['models'].items(); m['equations']=[{**e,'rhs':closed(e['rhs'])} for e in m['equations']]
    unindex.model(m,{},[0,0]); m['variables'][q]={k:v for k,v in {**m['variables'][q],'type':'unknown'}.items() if k!='default'}
    m['equations'].insert(0,{"lhs":q,"rhs":"_var"}); return d,n,m   # a name with declared axes: a scheme's `where` cannot see the axes of `_var` itself
def drop(m,*l): m['equations']=[e for e in m['equations'] if e['lhs'] not in l]; [m['variables'].pop(x) for x in l]
def rhs(m,l): return next(e for e in m['equations'] if e['lhs']==l)
MASS=[{"lhs":"M_n","rhs":op('+',op('*','c1h','mut'),'c2h')},{"lhs":"q_n","rhs":"q"}]
END={"lhs":"M_new","rhs":op('+','M_n',op('*','dt','dM_dt'))}
def save(d,n,m,name,what,f):
    m['variables']['inside']={**P(X,1.0),"description":"0 in the outermost cells, whose values are given, 1 elsewhere."}; r=m['equations'][-1]; r['rhs']=op('*','inside',r['rhs']); prune(m)
    d['models']={name:m}; d['metadata']={'name':name,'description':what}; d.pop('tests',None); m.pop('tests',None); json.dump(d,open(O+'/'+f,'w'),indent=1)
# ---- advection by the averaged mass fluxes; stages 1 and 2
d,n,m=load('scalar_advection.esm','q'); V=m['variables']; V.update(msfty=P(['x','y'],1.0),c1h=P(['lev'],1.0),c2h=P(['lev']),mut=P(['x','y'],1.0),dt=P(None,1.0),M_n=U(),q_n=U(),dM_dt=U(),M_new=U())
m['equations']=MASS+[{"lhs":"dM_dt","rhs":op('-',op('*','msfty',op('+',op('*','msftx',op('+',d_('ru','x'),d_('rv','y'))),d_('ww','lev'))))}]+[END]+m['equations']+[
 {"lhs":{"op":"D","args":["_var"],"wrt":"t"},"rhs":op('/',op('-',op('*','msfty','adv_q'),op('*','q_n','dM_dt')),'M_new')}]
save(d,n,m,'SpeciesAdvection',"Advection of a mixing ratio by WRF's averaged mass fluxes (5th order across, 3rd order in the vertical, by the rules named where it is mounted).",'species_advection.esm')
# ---- the positive-definite form; the last stage, in place of the one above
d,n,m=load('scalar_advection_pd.esm','q'); V=m['variables']; V.pop('q_n'); V.pop('Q_n'); V.update(q_n=U(),Q_n=U(),M_n=U(),dM_dt=U(),M_new=U(),mixing_n=P(X))
m['equations']=MASS+[{"lhs":"Q_n","rhs":op('+',op('*','M_n','q_n'),op('*','dt','mixing_n'))},{"lhs":"dM_dt","rhs":op('-',op('*','msfty',op('+',op('*','msftx',op('+','div_ru','div_rv')),d_('ww','lev'))))}]+[END]+m['equations']+[
 {"lhs":{"op":"D","args":["_var"],"wrt":"t"},"rhs":op('/',op('-',op('*','msfty','adv_q'),op('*','q_n','dM_dt')),'M_new')}]
save(d,n,m,'SpeciesAdvectionLimited',"The same advection with WRF's positive-definite limiter (advect_scalar_pd). mixing_n is SpeciesMixing.hdiff of the same species.",'species_advection_limited.esm')
# ---- horizontal mixing along the terrain-following levels; evaluated once, at the step's start
d,n,m=load('scalar_stress_diffusion.esm','f'); V=m['variables']
used=set(); want={'hdiff'}; E={e['lhs']:e for e in m['equations']}
while want: l=want.pop(); used.add(l); want|={x for x in unindex.o_syms(E[l]['rhs']) if x in E and x not in used}
m['equations']=[e for e in m['equations'] if e['lhs'] in used]; r=set().union(*[unindex.o_syms(e['rhs']) for e in m['equations']])
m['variables']={k:v for k,v in V.items() if k in used or k in r or k in SCHEME}; m['variables'].update(M_new=U(),M_n=P(X,1.0),dM_dt=P(X),dt=P(None,1.0)); m['equations'].append(END)
m['equations'].append({"lhs":{"op":"D","args":["_var"],"wrt":"t"},"rhs":op('/','hdiff','M_new')})
save(d,n,m,'SpeciesMixing',"Horizontal mixing of a mixing ratio with the Smagorinsky coefficient, along terrain-following levels (WRF diff_opt 2, km_opt 4). The vertical mixing is the chemistry's own.",'species_mixing.esm')
for f in sorted(x for x in os.listdir(O) if x.startswith("species_")):
    m,=json.load(open(O+'/'+f))['models'].values(); print(f,len(m['equations']),'equations;',unindex.reads(m['equations']),'index reads')
