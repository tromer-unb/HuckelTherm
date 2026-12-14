"""Exact vectorized periodic neighbor enumeration, avoids rare ASE neighborlist index bug."""
import numpy as np
from itertools import product
def neighbors(quantities,atoms,cutoff,**kwargs):
 p=atoms.positions;cell=np.asarray(atoms.cell);frac=p@np.linalg.inv(cell);inv=np.linalg.inv(cell)
 n=len(p)
 diff=p[None,:,:]-p[:,None,:]
 bound=np.ceil(cutoff*np.linalg.norm(inv,axis=0)+np.ptp(frac,axis=0)).astype(int)
 ranges=[range(-b,b+1) if periodic else [0] for b,periodic in zip(bound,atoms.pbc)]
 il=[];jl=[];rl=[];dl=[]
 for R in product(*ranges):
  R=np.array(R);d=diff+R@cell;r2=np.einsum('ijk,ijk->ij',d,d)
  keep=r2<cutoff**2
  if not R.any():np.fill_diagonal(keep,False)
  if keep.any():
   i,j=np.nonzero(keep);il.append(i);jl.append(j);rl.append(np.tile(R,(len(i),1)));dl.append(d[keep])
 data=dict(i=np.concatenate(il),j=np.concatenate(jl),S=np.concatenate(rl),D=np.concatenate(dl)) if il else dict(i=np.empty(0,dtype=int),j=np.empty(0,dtype=int),S=np.empty((0,3),dtype=int),D=np.empty((0,3)))
 assert np.all((data['i']>=0)&(data['i']<n)) and np.all((data['j']>=0)&(data['j']<n)), 'neighbor index integrity'
 data['d']=np.linalg.norm(data['D'],axis=1)
 return tuple(data[q] for q in quantities) if len(quantities)>1 else data[quantities]
