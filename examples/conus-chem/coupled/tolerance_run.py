# tolerance_run.py <coupled.run.json>: what the example's tolerance run needs in the coupled document: 1 molecule/cm3 by its name in the lists of tolerances, no entry for what is no state of the exchange or mixing leaves
# there (peroxies held at the call's start, O1D, O3P), no held conv (only the gas chemistry reads it in mixing ratios), and section moving's blocks (pointwise here: no band to name)
import json,sys
f=sys.argv[1]; r=json.load(open(f)); q=next(x for x in r['schedule']['sequence'] if x.get('id')=='chemistry')['sequence']
def w(x):
    if isinstance(x,dict):
        b=x.get('abstol')
        if isinstance(b,dict): x['abstol']={k:('CBMZColumn.one_molecule' if k.startswith('CBMZColumn.') else v) for k,v in b.items() if not k.endswith('_call') and k not in('CBMZColumn.O1D','CBMZColumn.O3P')}
        for k,v in x.items():
            if k in('hold','locate') and isinstance(v,list): x[k]=[n for n in v if n!='CBMZColumn.conv']
            w(v)
    elif isinstance(x,list): [w(v) for v in x]
w(q); m=next(x for x in q if x.get('id')=='section_moving'); assert m['linsolve']=='banded'; m['linsolve']='block_lu'
json.dump(r,open(f,'w'),indent=1); print(len(q[0]['control']['abstol']),'tolerances of the first leaf')
