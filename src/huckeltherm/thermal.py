"""Unified CIF -> EHT forces -> Phonopy/Phono3py transport prototype.
No external DFT forces. Planar C only; original overlap repulsion, sp or contracted p.
"""
import argparse,json,hashlib,sys,numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from ase import Atoms
from ase.io import read,write
from .relax import relax
from .model import Model,load_model,structure,classify
def as_ase(s):
 return Atoms(s.symbols,positions=s.positions,cell=s.cell,pbc=[1,1,0])
def init(name,backend,k,sc):
 global MODEL,REF
 MODEL=Model(name,k,backend);REF=MODEL.evaluate(as_ase(sc))[1]
def force(sc):return MODEL.evaluate(as_ase(sc))[1]-REF
def forces(scs,base,name,backend,k,workers,out,tag):
 valid=[i for i,s in enumerate(scs) if s is not None]
 fs=np.zeros((len(scs),len(base),3))
 # Workers are separate processes; map results to original displacement order.
 if backend=='cuda' or workers==1:
  init(name,backend,k,base)
  try:
   for i in valid:fs[i]=force(scs[i])
  finally:MODEL.close()
  np.save(out/f'{tag}_forces.npy',fs);return fs
 with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(name,backend,k,base)) as pool:
  for j,f in enumerate(pool.map(force,[scs[i] for i in valid],chunksize=1)):
   fs[valid[j]]=f
   if (j+1)%40==0:print(tag,j+1,'/',len(valid),flush=True)
 np.save(out/f'{tag}_forces.npy',fs)
 return fs
def main(argv=None):
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('cif');p.add_argument('--model',choices=['auto','carbon2d_sp2_v1','carbon2d_sp_sp2_v1'],default='auto');p.add_argument('--backend',choices=['stream','reference','cuda'],default='stream')
 p.add_argument('--k',type=int,nargs=2,default=[24,24]);p.add_argument('--fc2',type=int,nargs=2,default=[8,8]);p.add_argument('--fc3',type=int,nargs=2,default=[6,6])
 p.add_argument('--q',type=int,nargs='+',default=[21]);p.add_argument('--temperature',type=float,nargs='+',default=[300.])
 p.add_argument('--method',choices=['rta','lbte','both'],default='both');p.add_argument('--workers',type=int,default=4)
 p.add_argument('--thickness',type=float,default=3.35);p.add_argument('--h2',type=float,default=.001);p.add_argument('--h3',type=float,default=.03)
 p.add_argument('--fc3-cutoff',type=float,default=None);p.add_argument('--max-configs',type=int,default=5000)
 p.add_argument('--no-relax',action='store_true');p.add_argument('--harmonic-only',action='store_true');p.add_argument('--out',required=True)
 args=p.parse_args(argv);out=Path(args.out).resolve();out.mkdir(parents=True,exist_ok=True)
 assert not (out/'report.json').exists(),'Choose a fresh output directory'
 assert args.thickness>0 and args.h2>0 and args.h3>0 and min(args.temperature)>0
 assert args.workers>0 and min(args.k+args.fc2+args.fc3+args.q)>0
 a=structure(args.cif);name,coord=classify(a)
 if args.model!='auto' and args.model!=name:p.error('Explicit model conflicts with frozen topology classifier')
 if args.backend=='cuda' and args.workers!=1:p.error('CUDA backend requires --workers 1')
 par=load_model(name)
 k=tuple(args.k+[1]);d2=args.fc2+[1];d3=args.fc3+[1]
 assert all(k[i]%d2[i]==0 and k[i]%d3[i]==0 for i in range(3)),'k grid must be divisible by both supercells'
 import phonopy,phono3py
 from phonopy import Phonopy
 from phonopy.structure.atoms import PhonopyAtoms
 from phono3py import Phono3py
 rep=dict(status='started',input_cif=str(Path(args.cif).resolve()),input_sha256=hashlib.sha256(Path(args.cif).read_bytes()).hexdigest(),model=name,backend=args.backend,coordination=coord,parameters=par,FC2=d2,FC3=d3,k=k,h2=args.h2,h3=args.h3,FC3_cutoff_A=args.fc3_cutoff,thickness_A=args.thickness,temperatures=args.temperature,versions=dict(phonopy=phonopy.__version__,phono3py=phono3py.__version__),results=[],skipped=[])
 def save():(out/'report.json').write_text(json.dumps(rep,indent=2))
 save()
 if not args.no_relax:
  a,rel=relax(a,k,name,args.backend);rep['relaxation']=rel
  if rel['max_force']>1e-5 or max(abs(x) for x in rel['stress_N_m'])>.005:
   rep['status']='relaxation gate failed';save();return
 else:
  m=Model(name,k,args.backend);e,F=m.evaluate(a);m.close();rep['fixed_geometry_max_force']=float(np.max(np.linalg.norm(F,axis=1)))
  if rep['fixed_geometry_max_force']>1e-4:rep['status']='fixed geometry force gate failed';save();return
 if classify(a)[0]!=name or sorted(classify(a)[1])!=sorted(coord):rep['status']='topology gate failed';save();return
 write(out/'relaxed.extxyz',a)
 u=PhonopyAtoms(symbols=a.get_chemical_symbols(),cell=a.cell.array,scaled_positions=a.get_scaled_positions())
 ph=Phonopy(u,np.diag(d2),primitive_matrix=np.eye(3),symprec=1e-4)
 ph.generate_displacements(distance=args.h2,is_plusminus=True)
 ph.forces=forces(ph.supercells_with_displacements,ph.supercell,name,args.backend,tuple(k[i]//d2[i] for i in range(3)),args.workers,out,'fc2')
 ph.produce_force_constants();ph.symmetrize_force_constants()
 np.save(out/'fc2.npy',ph.force_constants);ph.save(filename=str(out/'phonopy.yaml'),settings={'force_constants':True})
 # Full Gamma-centered transport meshes and separate near-Gamma QA, no clipping.
 near=np.array([s*np.array([np.cos(t),np.sin(t),0]) for s in [.001,.005,.01,.02,.05] for t in np.linspace(0,2*np.pi,24,endpoint=False)])
 ph.run_qpoints(near);rep['near_Gamma_min_THz']=float(ph.qpoints.frequencies.min())
 good=[];mesh_info=[]
 for q in args.q:
  ph.run_mesh([q,q,1],is_mesh_symmetry=False,is_gamma_center=True,with_eigenvectors=True)
  qs=ph.mesh.qpoints;f=ph.mesh.frequencies;non=np.linalg.norm(qs-np.rint(qs),axis=1)>1e-8
  minf=float(f[non].min());mesh_info.append(dict(q=q,min_nonGamma_THz=minf,negative_nonGamma=int((f[non]<0).sum())))
  z=np.sum(abs(ph.mesh.eigenvectors[:,2::3,:])**2,axis=1)
  edges=np.linspace(0,max(80,float(f.max())+1),321);dos,_=np.histogram(f[f>1e-4],bins=edges)
  cv=[]
  for T in args.temperature:
   xx=f[f>1e-4]*4.135667696e-3/(2*8.617333262e-5*T);cv.append(float(np.sum((xx/np.sinh(xx))**2)*8.617333262e-5/(len(qs)*len(a))))
  np.savez(out/f'harmonic_q{q}.npz',q=qs,freq_THz=f,polarization_z=z,dos_freq_THz=(edges[:-1]+edges[1:])/2,dos_per_atom_THz=dos/(len(qs)*len(a)*np.diff(edges)),cv_eV_atom_K=cv,temperature_K=args.temperature)
  if minf>0:good.append(q)
  else:rep['skipped'].append(dict(q=q,reason='nonpositive non-Gamma frequencies'))
 rep['harmonic_meshes']=mesh_info;save()
 if args.harmonic_only:rep['status']='harmonic complete';save();return
 if not good:rep['status']='no stable transport mesh';save();return
 if rep['near_Gamma_min_THz']<-.001:rep['status']='long wavelength stability gate failed';save();return
 rep['long_wave_warning']=bool(rep['near_Gamma_min_THz']<-1e-4)
 ph3=Phono3py(u,np.diag(d3),primitive_matrix=np.eye(3),phonon_supercell_matrix=np.diag(d2),symprec=1e-4)
 assert np.allclose(ph3.phonon_supercell.positions,ph.supercell.positions)
 ph3.generate_displacements(distance=args.h3,cutoff_pair_distance=args.fc3_cutoff)
 scs=ph3.supercells_with_displacements;rep['FC3_configurations']=len(scs);rep['FC3_nonempty_configurations']=sum(x is not None for x in scs);save()
 if rep['FC3_nonempty_configurations']>args.max_configs:rep['status']='FC3 budget gate';save();return
 ph3.forces=forces(scs,ph3.supercell,name,args.backend,tuple(k[i]//d3[i] for i in range(3)),args.workers,out,'fc3')
 ph3.produce_fc3();ph3.symmetrize_fc3(options='level=3');ph3.fc2=ph.force_constants.copy()
 np.save(out/'fc3.npy',ph3.fc3);ph3.save(filename=str(out/'phono3py.yaml'))
 area=float(np.linalg.norm(np.cross(a.cell[0],a.cell[1])));vac=float(abs(np.linalg.det(a.cell.array))/area);factor=vac/args.thickness
 for q in good:
  for meth in (['rta','lbte'] if args.method=='both' else [args.method]):
   ph3.mesh_numbers=[q,q,1];ph3.init_phph_interaction()
   ph3.run_thermal_conductivity(temperatures=args.temperature,is_LBTE=meth=='lbte',is_isotope=False,is_N_U=meth=='rta')
   t=ph3.thermal_conductivity;K=np.asarray(t.kappa).reshape(-1,6)*factor
   row=dict(q=q,method=meth,temperature_K=args.temperature,kappa_W_mK=K.tolist(),sheet_conductance_W_K=(K*args.thickness*1e-10).tolist())
   if meth=='lbte':
    ev=np.asarray(t.collision_eigenvalues);row.update(min_collision_eigenvalue=float(ev.min()),negative_collision_eigenvalues=int((ev<-1e-8).sum()),valid_collision=bool(ev.min()>=-1e-8))
   else:
    mode=np.asarray(t.mode_kappa)*factor/(q*q)
    gamma=np.asarray(t.gamma);tau=np.full_like(gamma,np.nan);mask=gamma>1e-12;tau[mask]=1/(4*np.pi*gamma[mask])
    data=dict(freq_THz=t.frequencies,qpoints=t.qpoints,weights=t.grid_weights,group_velocities_A_THz=t.group_velocities,mode_heat_capacities_eV_K=t.mode_heat_capacities,gamma_THz=gamma,tau_ps=tau,mode_kappa_W_mK=mode)
    if hasattr(t,'get_gamma_N_U'):
     gn,gu=t.get_gamma_N_U()
     if gn is not None:data.update(gamma_N=gn,gamma_U=gu)
    np.savez(out/f'rta_q{q}.npz',**data)
   rep['results'].append(row);save();print(row,flush=True)
 rep['status']='transport complete';save()
if __name__=='__main__':main()
