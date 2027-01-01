"""held_rain.py <cumulus state .esm> <weather run config>...: RAINCV as WRF keeps it. The cumulus driver sets it at the start of the step
(module_first_rk_step_part1.F) and chem_driver reads that value after solve_em, so it is a state set by cu_capture beside the tendencies."""
import json,sys
f,*runs=sys.argv[1:]; d=json.load(open(f)); m=next(iter(d['models'].values())); V=m['variables']; E=m['equations']
if 'raincv_next' not in V:
    v={}
    for k,x in V.items():
        if k=='raincv':
            v[k]={"type":"unknown","units":"mm","default":0.0,"shape":["x","y"],"description":"Convective precipitation of this step (WRF RAINCV), held over the step: cu_capture sets it before the split from raincv_next. What runs after the dynamics in the same step, the chemistry above all, reads this value, as chem_driver reads grid%raincv; the scheme evaluated on the state after the dynamics would give another."}
            v['raincv_next']={**x,"description":"Convective precipitation the scheme gives at the state it is evaluated at, PRATEC dt; the run config's map cu_capture hands it to raincv."}
        else: v[k]=x
    m['variables']=v
    def ren(o): return 'raincv_next' if o=='raincv' else [ren(x) for x in o] if isinstance(o,list) else {k:ren(x) for k,x in o.items()} if isinstance(o,dict) else o
    m['equations']=E=[{**e,'lhs':ren(e['lhs']),'rhs':ren(e['rhs'])} for e in E]
    i=next(i for i,e in enumerate(E) if e['lhs']=={"op":"D","args":["rainc"],"wrt":"t"}); E.insert(i+1,json.loads(json.dumps(E[i]).replace('"rainc"','"raincv"')))
    json.dump(d,open(f,'w'),indent=1)
for r in runs:
    c=json.load(open(r)); O=c['operators']; O['cu_capture']['map']['CuSt.raincv']='CuSt.raincv_next'; h=O['cu_hold']['select']['variables']
    if 'CuSt.raincv' not in h: h.insert(h.index('CuSt.rainc')+1,'CuSt.raincv')
    json.dump(c,open(r,'w'),indent=1)
