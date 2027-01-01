"""unindex.py <file.esm> ... : rewrite equations that index every operand at the cell of the result as equations of whole fields.

<i,j,k>(a[i,j,k]*b[k]) becomes a*b where the axes' names say the same (esm-spec 4.3.4). An equation is rewritten whole or left
alone: any offset, constant index, reduction, bare loop symbol or guard on a symbol leaves it. Prints counts; -n only counts."""
import json,sys
class No(Exception): pass
def strip(e,sym,shape):
    """the expression without its same-cell reads; raises No if a symbol is used in any other way"""
    if isinstance(e,str):
        if e in sym: raise No('bare symbol')
        return e
    if not isinstance(e,dict): return e
    o=e.get('op')
    if o=='index':
        b,ix=e['args'][0],e['args'][1:]
        if not all(isinstance(x,str) and x in sym for x in ix): raise No('offset or constant index')
        if len(set(ix))<len(ix): raise No('repeated symbol')
        want=[sym[x] for x in ix]
        if isinstance(b,str):
            if shape(b)!=want: raise No('axes of '+b)
            return b
        if ix!=list(sym): raise No('part of an expression')
        if o_syms(b)&set(sym): raise No('symbol inside an indexed expression')
        return b
    if o in('faq','makearray'): raise No('inner '+o)
    if o=='const' or 'value' in e: return e
    if any(k not in('op','args') for k in e): raise No('op with fields '+str(o))
    return {**e,'args':[strip(x,sym,shape) for x in e['args']]}
def o_syms(e):
    if isinstance(e,str): return {e}
    if isinstance(e,dict): return set().union(*[o_syms(v) for k,v in e.items() if k!='op'],set())
    if isinstance(e,list): return set().union(*[o_syms(v) for v in e],set())
    return set()
def reads(e): return (e.get('op')=='index')+sum(map(reads,e.values())) if isinstance(e,dict) else sum(map(reads,e)) if isinstance(e,list) else 0
def model(m,why,done):
    V=m.get('variables',{})
    def shape(n): return V.get(n,{}).get('shape') if n in V else None
    for e in m.get('equations',[]):
        r=e['rhs']
        if not(isinstance(r,dict) and r.get('op')=='faq'): continue
        try:
            if any(k not in('op','args','expr','output_idx','ranges') for k in r) or r.get('args'): raise No('faq with a reduction, a filter or arguments')
            sym={}
            for s in r['output_idx']:
                g=r['ranges'].get(s) if isinstance(s,str) else None
                if not(isinstance(g,dict) and list(g)==['from']): raise No('range not a whole axis')
                sym[s]=g['from']
            if set(r['ranges'])!=set(sym): raise No('reduction')
            l=e['lhs'] if isinstance(e['lhs'],str) else e['lhs']['args'][0]
            if not isinstance(l,str) or shape(l)!=list(sym.values()): raise No('left side has other axes')
            n=reads(r)
            if not n: raise No('no index read')      # an array of zeros is a term a run can hold; a plain 0 is not
            x=strip(r['expr'],sym,shape)
            if not isinstance(x,dict): why['copy or constant']=why.get('copy or constant',0)+1
            e['rhs']=x; done[0]+=1; done[1]+=n
        except No as z: why[str(z)]=why.get(str(z),0)+1
    for s in m.get('subsystems',{}).values(): model(s,why,done)
if __name__=='__main__':
    dry='-n' in sys.argv; T=[0,0]; W={}
    for f in [a for a in sys.argv[1:] if a!='-n']:
        s=open(f).read(); d=json.loads(s); t=[0,0]
        for m in d.get('models',{}).values(): model(m,W,t)
        T[0]+=t[0]; T[1]+=t[1]
        if t[0] and not dry:
            form=[(k,a) for k in(2,1,4) for a in(False,True) if s.rstrip('\n')==json.dumps(json.loads(s),indent=k,ensure_ascii=a)] or [(2,False)]
            open(f,'w').write(json.dumps(d,indent=form[0][0],ensure_ascii=form[0][1])+'\n'*(len(s)-len(s.rstrip('\n'))))
        if t[0]: print(f"{t[0]:4d} equations, {t[1]:4d} reads  {f.split('/')[-1]}")
    print('total',T,'left:',sorted(W.items(),key=lambda x:-x[1])[:14])
