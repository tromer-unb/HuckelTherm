"""Frozen models, preflight classifier and backend factory."""
import json,hashlib,numpy as np
from pathlib import Path
from ase.io import read
from .neighbors import neighbors
from .reference import EHT
from .streaming import StreamEHT
ROOT=Path(__file__).parent
def load_model(name):
 if name not in ('carbon2d_sp2_v1','carbon2d_sp_sp2_v1'):raise ValueError('Unknown frozen model')
 p=ROOT/'models'/f'{name}.json';m=json.loads(p.read_text())
 manifest=json.loads((ROOT/'models/freeze_manifest.json').read_text())
 expected=next(v for k,v in manifest['model_files'].items() if Path(k).name==p.name)
 if hashlib.sha256(p.read_bytes()).hexdigest()!=expected:raise ValueError('Frozen model hash mismatch')
 return m
def structure(path):
 a=read(path)
 if set(a.get_chemical_symbols())!={'C'} or np.ptp(a.positions[:,2])>=1e-4:raise ValueError('Only planar elemental carbon is supported')
 if np.max(abs(a.cell.array[:2,2]))>1e-6 or np.max(abs(a.cell.array[2,:2]))>1e-6:raise ValueError('Orient the sheet in xy and vacuum along z')
 a.pbc=[1,1,0];a.set_cell([a.cell[0],a.cell[1],[0,0,20]],scale_atoms=False);a.center(axis=2);a.wrap()
 return a
def classify(a):
 i=neighbors('i',a,1.85);c=np.bincount(i,minlength=len(a))
 if np.all(c==3):return 'carbon2d_sp2_v1',c.tolist()
 if np.all(np.isin(c,[2,3])) and np.any(c==2):return 'carbon2d_sp_sp2_v1',c.tolist()
 raise ValueError(f'Coordination outside frozen model domain: {c.tolist()}')
class Model:
 def __init__(self,name,k,backend='stream'):
  m=load_model(name);self.rep=m['repulsion'];self.backend=backend
  kw=dict(A=self.rep['A_eV'],params=m['electronic'])
  self.gpu=None
  if backend=='cuda':
   from .cuda_solver import CudaEigh
   self.gpu=CudaEigh()
  self.m=EHT(['C'],k,**kw) if backend=='reference' else StreamEHT(['C'],k,solver=self.gpu,**kw)
 def evaluate(self,a,forces=True,parts=False):
  z=self.m.evaluate(a,forces=forces,parts=parts)
  if self.rep['type']=='overlap_norm':return z
  i,j,d=neighbors('ijD',a,self.rep['r0_A']);r=np.linalg.norm(d,axis=1);x=np.maximum(self.rep['r0_A']-r,0);B=self.rep['B_eV_A4'];er=B*np.sum(x**4)/2
  if not forces:return (z[0]+er,z[1],z[2]+er) if parts else z+er
  e,f=z;g=(-2*B*x**3/r)[:,None]*d
  np.add.at(f,i,g);np.add.at(f,j,-g);return e+er,f
 def close(self):
  if self.gpu is not None:self.gpu.close()
