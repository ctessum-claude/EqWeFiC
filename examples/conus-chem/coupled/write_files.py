"""write_files.py <WRF-Chem run with every photolysis rate in its history> <WRF-Chem source> <EqWeFiC checkout> <column case> <out>: the coupled run's three
input files, in the names, units and axis order (x, y, lev, bin, comp) of couplings/lib/{species_boundary,chemistry_input}.esm."""
import glob,os,sys
from pathlib import Path
import netCDF4 as nc,numpy as np
run,wrf,ew,case,out=sys.argv[1:]; sys.path[:0]=[ew+'/validation/wrfchem-column/multistep',ew+'/examples/chem-column',ew+'/tools']
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import stepdata as sd,msrun
from inflow_profiles import Profiles
os.makedirs(out,exist_ok=True); g=lambda f:nc.Dataset(f); mw=msrun.case_mw(Path(case)); wi=g(run+'/wrfinput_d01'); h=g(glob.glob(run+'/wrfout_d01*')[0])
for d in(wi,h): d.set_auto_mask(False)
nx,ny,nz=(len(wi.dimensions[k]) for k in('west_east','south_north','bottom_top'))
def new(name,steps):
    d=nc.Dataset(f'{out}/{name}.nc','w'); [d.createDimension(k,n) for k,n in (('Time',steps),('x',nx),('y',ny),('lev',nz),('bin',8),('comp',10))]; d.source='WRF-Chem chem_opt 170, examples/conus-chem'; return d
def put(d,n,a,dims): d.createVariable(n,'f8',('Time',)+dims,fill_value=False)[:]=a
# WRF-Chem fills its species when it starts, not in wrfinput: the history's first record is the start
f=lambda n:h[n][0].astype(float).transpose(2,1,0); X=('x','y','lev'); names={k.lower():k for k in h.variables if h[k].ndim==4 and h[k].shape[1]==nz}; w=lambda n:f(names[n])
P=Profiles(wrf); z=(h['PH'][0]+h['PHB'][0]).transpose(2,1,0)/9.81; z=0.5*(z[...,1:]+z[...,:-1]); q=lambda n:P.value(n,z)
d=new('species_start',1); absent=[]
for sp,c in sd.KPP2CHEM.items():
    if c in names: put(d,sp,w(c)[None],X); put(d,sp+'_inflow',q(c)[None],X)
    else: absent.append(sp)
B=[f'{b:02d}' for b in range(1,9)]
for s,w_ in(('',w),('_inflow',q)):
    put(d,'r'+s,np.stack([np.stack([w_(f'{c}_a{b}')/(sd.FAN*1e6*mw[i]) for i,c in enumerate(sd.COMPS)],-1) for b in B],-2)[None],X+('bin','comp'))
    put(d,'n'+s,np.stack([w_(f'num_a{b}')/sd.FAN for b in B],-1)[None],X+('bin',))
    for n,c in(('water_out','water'),('hysw_out','hysw')): put(d,n+s,np.stack([w_(f'{c}_a{b}')/(sd.FAN*1e6*18.016) for b in B],-1)[None],X+('bin',))
d.close(); steps=h.dimensions['Time'].size-1; d=new('photolysis',steps)
for j,p in sd.PHOTO.items(): put(d,j,h[f'PHOTR{p+1}'][1:].astype(float).transpose(0,3,2,1)/60,X)   # the history after a step holds the rates the step used
d.close(); e=g(run+'/wrfchemi_00z_d01'); e.set_auto_mask(False); d=new('emissions',12)
# emiss_opt = 4 (ecbmz_mosaic) does not read e_pm_10: WRF-Chem runs with 0 whatever the file holds
for k in sd.GAS_FIELDS+sd.AER_FIELDS: put(d,f'E_{k}',(k!='pm_10')*e[f'E_{k}'.upper()][:,0].astype(float).transpose(0,2,1),('x','y'))
d.close(); print('photolysis steps',steps,'; species not in the file, start 0:',absent)
