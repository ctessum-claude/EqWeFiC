"""count_transported.py <case> [--esm esm]: does every species carry each transport term, and nothing else?

An `operator_compose` entry reaches the states its target has when the entry is applied: a species that an earlier entry has merged
away onto another name would lose its transport with no message. This flattens the coupled document's chemistry for one column, with
its coupling entries in their own order and each transport replaced by a marked loss, D(_var) = -k _var, and reads the result."""
import argparse,copy,json,os,shutil,subprocess,sys,tempfile
p=argparse.ArgumentParser(); p.add_argument('case'); p.add_argument('--esm',default='esm'); a=p.parse_args(); c=a.case+'/couplings/'
d=json.load(open(c+'coupled.esm')); K=('Advection','AdvectionLimited','Mixing'); T=[g+x for g in('Gas','Section') for x in K]
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from species import GASES,SECTIONS
keep={k for k,v in d['models'].items() if v.get('ref','').startswith('../chem/')}|set(d['reaction_systems'])|set(T)
d['models']={k:copy.deepcopy(v) for k,v in d['models'].items() if k in keep}
for k in('models','reaction_systems'):
    for m in d[k].values(): m.pop('lift_over',None)
for t in T: d['models'][t]={"variables":{"k":{"type":"parameter","units":"1/s","default":0.0}},"equations":[{"lhs":{"op":"D","args":["_var"],"wrt":"t"},"rhs":{"op":"*","args":[{"op":"-","args":["k"]},"_var"]}}]}
def ends(e):
    if e['type']=='variable_map': return {e['from'].split('.')[0],e['to'].split('.')[0]}
    return set(e['bind'].values()) if 'bind' in e else set(e.get('systems',[]))
E=[]
for e in d['coupling']:
    if not ends(e)<=keep or e['type']=='variable_map' and ends(e)&set(T): continue
    e=copy.deepcopy(e); 
    if ends(e)&set(T): e.pop('operator_imports',None)
    E.append(e)
d['coupling']=E; r=json.load(open(a.case+'/chem/couplings/mx_w_r15_grid.run.json')); r.pop('lifts',None); r.pop('output',None)
r.update(esm_integrator='0.1.0',model='count_transported.tmp.esm')
r['operators'].update({t:{"select":{"components":[t]}} for t in T}); r['schedule']['sequence']=[{"leaf":t,"alg":"ForwardEuler","dt":"step"} for t in T]+r['schedule']['sequence']
f=c+'count_transported.tmp'; json.dump(d,open(f+'.esm','w')); json.dump(r,open(f+'.run.json','w')); out=tempfile.mkdtemp(dir=a.case)
try:
    q=subprocess.run([a.esm,'plan',f+'.run.json','--out',out+'/plan'],capture_output=True,text=True)
    if q.returncode: sys.exit('\n'.join(x for x in q.stderr.splitlines() if not x.startswith(('warning','Planning')))[-1500:])
    O=json.load(open(out+'/plan/plan.json'))['operators']
finally: os.remove(f+'.esm'); os.remove(f+'.run.json'); shutil.rmtree(out)
want=set(GASES)|set(SECTIONS); bad=0; n=lambda s: len(set(GASES)&s)+sum(v for k,v in SECTIONS.items() if k in s)
print(f'{len(want)} states should be transported: {len(GASES)} gases and {len(SECTIONS)} arrays of the sections, {n(want)} species')
for k in K:
    g,s=(set(O.get(x+k,{}).get('writes',[])) for x in('Gas','Section')); got=g|s; bad+=got!=want or bool(g&s)
    print(f'{k}: {len(got)} states, {n(got)} species; without it: {sorted(want-got)}; carried but should not be: {sorted(got-want)}; carried twice: {sorted(g&s)}')
sys.exit(bad>0)
