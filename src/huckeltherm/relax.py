import numpy as np
from .model import Model
from ase.calculators.calculator import Calculator,all_changes
from ase.optimize import BFGS
from scipy.optimize import minimize
def relax(a,k,name,backend):
 m=Model(name,k,backend)
 class Calc(Calculator):
  implemented_properties=['energy','forces']
  def calculate(self,atoms=None,properties=['energy'],system_changes=all_changes):
   super().calculate(atoms,properties,system_changes);e,f=m.evaluate(atoms);self.results={'energy':e,'forces':f}
 def internal(b):
  b.calc=Calc();BFGS(b,logfile=None,maxstep=.03).run(fmax=1e-7,steps=150)
  return float(np.max(np.linalg.norm(b.get_forces(),axis=1)))
 def deform(b,x):
  c=b.copy();M=np.eye(3);M[:2,:2]=[[1+x[0],x[2]/2],[x[2]/2,1+x[1]]];c.set_cell(b.cell.array@M.T,scale_atoms=True);return c
 for i in range(8):
  fm=internal(a)
  def e(x):return m.evaluate(deform(a,x),False)/len(a)
  def jac(x):
   h=1e-5;return np.array([(e(x+h*v)-e(x-h*v))/(2*h) for v in np.eye(3)])
  o=minimize(e,np.zeros(3),jac=jac,method='L-BFGS-B',bounds=[(-.04,.04)]*3,options={'ftol':1e-14,'gtol':1e-8,'maxiter':50})
  a=deform(a,o.x)
  if np.linalg.norm(o.x)<1e-7:break
 fm=internal(a);stress=jac(np.zeros(3))*len(a)/np.linalg.norm(np.cross(a.cell[0],a.cell[1]))*16.021766208
 m.close()
 return a,dict(max_force=fm,stress_N_m=stress.tolist())
