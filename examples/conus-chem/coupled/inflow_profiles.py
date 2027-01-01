"""WRF-Chem's fixed inflow values for chem_opt 170 with gas_bc_opt = aer_bc_opt = 1 (flow_dep_bdy_chem, bdy_chem_value, bdy_chem_value_cbmz,
bdy_chem_value_mosaic), read from WRF-Chem's own source: value(name, z) for a species as WRF-Chem names it, at heights z [m]."""
import re,numpy as np
class Profiles:
    def __init__(self,wrf):
        s=open(wrf+'/chem/module_input_chem_data.F').read(); kx=16; s=re.sub(r'(?m)^\s*!.*$','',s); s=re.sub(r'(?m)!.*$','',s).replace('&','')
        def nums(t):
            out=[]
            for x in t.split(','):
                x=x.strip(); m=re.match(r'(kxm1|kx|\d+)\*(.*)',x); n=1
                if m: n={'kx':kx,'kxm1':kx-1}.get(m[1]) or int(m[1]); x=m[2]
                out+=[float(x.replace('D','E'))]*n
            return out
        self.xl={int(a):nums(b) for a,b in re.findall(r'DATA\s*\(xl\((\d+)\s*,\s*k_loop\)\s*,\s*k_loop=1,kx\)\s*/([^/]*)/',s)}
        self.z=nums(re.search(r'DATA\s+ZFA_BDY/([^/]*)/',s)[1]); self.dens=nums(re.search(r'DATA\s+dens/([^/]*)/',s)[1])
        t=s[s.index('SUBROUTINE setup_gasprofile_map_cbmz'):]; get=lambda n:re.search(n+r'\(1:listlast\)\s*=\s*\(/(.*?)/\)',t,re.S)[1]
        iref=[int(x) for x in nums(get('iref'))]; frac=nums(get('fracref')); names=[x.strip().lower() for x in re.findall(r"'([^']*)'",get('ggnam'))]
        self.map=dict(zip(names,zip(iref,frac))); self.map.update(hc3=(26,1.),hc5=(13,1.),hc8=(11,1.)); assert len(self.map)==36 and len(self.xl)==34
        r=open(wrf+'/Registry/registry.chem').read(); p=re.search(r'package\s+\S+\s+chem_opt==170\s+-\s+(.*)',r)[1]; self.order=re.search(r'chem:([^;\s]*)',p)[1].lower().split(',')
    def table(self,name,z):
        i,f=self.map[name]; kx=16; zp=[0.5*(self.z[k]+self.z[k+1]) for k in range(kx)]; c=self.xl[i][::-1]
        if i>=34-6: c=[a/b for a,b in zip(c,self.dens[::-1])]
        return f*np.interp(z,zp,c)*1e6
    def value(self,name,z):
        o=self.order; at=o.index(name); z=np.asarray(z,float)
        if o.index('so2')<=at<=o.index('ho2'): return self.table(o[at] if at<len(self.map)-3 else name,z)
        if name=='hcl': return np.interp(z,[1000.,2500.],[4e-4,1e-4])
        if name=='par': return sum(w*self.table(n,z) for n,w in dict(ald=.4,hc3=2.9,hc5=4.8,hc8=7.9,ket=.9,oli=2.8,olt=1.8,ora2=1.).items())
        return np.full(z.shape,1e-20 if o.index('hcl')<=at<=o.index('isopo2') or re.search(r'_a\d\d$',name) else 1e-16)
if __name__=='__main__':
    import sys,glob,netCDF4 as nc
    P=Profiles(sys.argv[1]); h=nc.Dataset(glob.glob(sys.argv[2]+'/wrfout_d01*')[0]); h.set_auto_mask(False); H={k.lower():k for k in h.variables if h[k].ndim==4}
    print('order',P.order[:36]); 
    for t in(0,1):
        z=(h['PH'][t]+h['PHB'][t])/9.81; z=0.5*(z[1:]+z[:-1]); u,v=h['U'][1],h['V'][1]; row=np.s_[:,3:-3,0]; m=u[:,3:-3,0]>0.5
        print('heights of step',t,{n:float('%.1e'%np.max(np.abs(P.value(n,z)[row]/h[H[n]][1][row]-1)[m])) for n in('co','eth','o3','hno3','so2','nh3','pan','ch4','hcl','par','h2o2','op1','ol2','ch3oh','bc_a05','oin_a05','num_a05') if n in P.order})
