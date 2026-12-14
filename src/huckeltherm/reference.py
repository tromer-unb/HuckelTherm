"""General sp EHT + overlap norm repulsion, no DFT reference.
Frozen carbon sp5 or native B,N parameters; global K explicitly selected."""
import numpy as np
from dataclasses import replace
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import expit,xlogy
from ._eht.basis import Atom,read_parameter_table,make_basis
from ._eht.overlap import overlap_block
from ._eht.coupling import coupling
from .neighbors import neighbors as neighbor_list
from pathlib import Path
import hashlib,json
from ase import Atoms
from ase.build import bulk
from itertools import product
def switch(r,lo,hi):
 t=np.clip((r-lo)/(hi-lo),0,1);return 1-t**3*(10-15*t+6*t*t)
def geometry(mat,a,c=None):
 if mat in ('diamond','cbn'):return bulk('C' if mat=='diamond' else 'BN','diamond' if mat=='diamond' else 'zincblende',a=a)
 v=[[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,20 if c is None else c]]
 if mat in ('graphene','hbn'):return Atoms('C2' if mat=='graphene' else 'BN',scaled_positions=[[0,0,.5],[1/3,2/3,.5]],cell=v,pbc=[1,1,0])
 if mat=='graphite':return Atoms('C4',scaled_positions=[[0,0,0],[1/3,2/3,0],[0,0,.5],[2/3,1/3,.5]],cell=v,pbc=True)
 if mat=='hbn_bulk':return Atoms('BNNB',scaled_positions=[[0,0,0],[1/3,2/3,0],[0,0,.5],[1/3,2/3,.5]],cell=v,pbc=True)
 raise ValueError(mat)
class EHT:
 def __init__(self,symbols,mesh,A=22.40162904437497,K=None,cutoff=11.,smear=.05,params=None):
  self.A=A;self.cutoff=cutoff;self.smear=smear;self.mesh=tuple(mesh)
  self.repulsion=None if params is None else params.get('repulsion')
  if self.repulsion is not None:
   assert self.repulsion['type']=='smooth_coordination'
   self.alpha,self.beta,self.rho0,self.coord0,self.qc,self.mcoord=(float(self.repulsion[x]) for x in ['alpha','beta','rho0','coord0','qc','mcoord'])
   assert min(self.alpha,self.rho0,self.coord0,self.qc,self.mcoord)>0

  self.q=np.array(list(product(*(np.arange(n)/n for n in mesh))))
  self.species=sorted(set(symbols));self.orbs={};self.val={};self.spl={}
  assert params is not None
  es,ep,k,zs,zp,cp= (params['Es'],params['Ep'],params['K'],params['zeta_s'],tuple(params['zeta_p']),tuple(params['coeff']))
  self.K=k if K is None else K
  assert len(zp)==len(cp) and len(zp) in (1,2) and min(zp)>0 and zs>0
  self.param_signature=hashlib.sha256(json.dumps([es,ep,k,zs,zp,cp,cutoff],sort_keys=True).encode()).hexdigest()[:20]
  tab=read_parameter_table()
  for s in self.species:
   sh=tab[s]['shells'];self.val[s]=tab[s]['valence']
   if s=='C':sh=tuple(replace(x,energy=es if x.l==0 else ep,zetas=(zs,) if x.l==0 else zp,coeffs=(1.,) if x.l==0 else cp) for x in sh)
   o=make_basis([Atom(s,np.zeros(3),self.val[s],sh)]);assert [x.label for x in o]==['s','px','py','pz'];self.orbs[s]=o
  grid=np.linspace(.7,cutoff,521)
  for s,t in product(self.species,repeat=2):
   path=Path(__file__).parent/'data'/f'spl_{s}_{t}_{self.param_signature}_521.npz'
   z=np.load(path);assert np.allclose(z['grid'],grid);val=z['vals']
   self.spl[s,t]=CubicSpline(grid,val)
 def blocks(self,d,si,sj):
  r=np.linalg.norm(d,axis=1)
  if np.any(r<.7):raise ValueError('distance below spline domain')
  v=np.zeros((len(r),5))
  for pair,sp in self.spl.items():
   idx=(si==pair[0])&(sj==pair[1]);v[idx]=sp(np.minimum(r[idx],self.cutoff))
  v*=switch(r,self.cutoff-2,self.cutoff)[:,None]
  u=d/r[:,None];z=np.zeros((len(r),4,4));z[:,0,0]=v[:,0]
  z[:,0,1:]=v[:,1,None]*u;z[:,1:,0]=v[:,2,None]*u
  z[:,1:,1:]=v[:,3,None,None]*np.eye(3)+(v[:,4]-v[:,3])[:,None,None]*u[:,:,None]*u[:,None,:]
  return z
 def evaluate(self,atoms,forces=True,parts=False,bands=False):
  n=len(atoms);no=4*n;sy=np.array(atoms.get_chemical_symbols())
  eps=np.array([o.energy for s in sy for o in self.orbs[s]])
  ff=coupling(eps,self.K)
  i,j,R,d=neighbor_list('ijSD',atoms,self.cutoff)
  rv,ri=np.unique(R,axis=0,return_inverse=True);phase=np.exp(2j*np.pi*self.q@rv.T)
  B=self.blocks(d,sy[i],sy[j]);SB=np.zeros((len(rv),n,4,n,4));SB[ri,i,:,j,:]=B
  S=np.einsum('kr,rij->kij',phase,SB.reshape(len(rv),no,no));S+=np.eye(no);H=S*ff
  H[:,np.arange(no),np.arange(no)]+=eps*(1-self.K)
  H=(H+H.conj().transpose(0,2,1))/2;S=(S+S.conj().transpose(0,2,1))/2
  res=[eigh(h,s,eigvals_only=not forces) for h,s in zip(H,S)]
  E=np.array([x[0] for x in res] if forces else res)
  if bands:return E, np.array([np.linalg.eigvalsh(x).min() for x in S])
  nq=len(self.q);count=sum(self.val[s] for s in sy)*nq/2;t=self.smear
  mu=brentq(lambda x:expit((x-E)/t).sum()-count,E.min()-50*t,E.max()+50*t,xtol=1e-12)
  prob=expit((mu-E)/t);occ=2*prob
  entropy=2*t*np.sum(xlogy(prob,prob)+xlogy(1-prob,1-prob))/nq
  el=np.sum(occ*E)/nq+entropy
  if self.repulsion is None:
   rep=self.A*np.sum(B*B)/2;w=self.A/2
  else:
   Q=np.einsum('nij,nij->n',B,B);rho=np.bincount(i,Q,minlength=n)
   qpow=Q**self.mcoord;coord=np.bincount(i,qpow/(qpow+self.qc**self.mcoord),minlength=n)
   assert np.all(rho>0) and np.all(coord>0)
   phi=self.rho0*(rho/self.rho0)**self.alpha*(coord/self.coord0)**self.beta
   rep=self.A*phi.sum()/2
   dw=self.mcoord*self.qc**self.mcoord*Q**(self.mcoord-1)/(qpow+self.qc**self.mcoord)**2
   w=self.A*phi[i]/2*(self.alpha/rho[i]+self.beta*dw/coord[i])
  energy=el+rep
  if not forces:return (energy,el,rep) if parts else energy
  C=np.array([r[1] for r in res]);P=(C*occ[:,None,:])@C.conj().transpose(0,2,1);W=(C*(occ*E)[:,None,:])@C.conj().transpose(0,2,1)
  D=np.einsum('kr,kij->rij',phase,(P*ff-W).conj()).real/nq
  D=D.reshape(len(rv),n,4,n,4)[ri,i,:,j,:]
  F=np.zeros((n,3));h=1e-4
  for ax in range(3):
   dp=d.copy();dm=d.copy();dp[:,ax]+=h;dm[:,ax]-=h
   bp=self.blocks(dp,sy[i],sy[j]);bm=self.blocks(dm,sy[i],sy[j])
   g=np.einsum('nij,nij->n',D,(bp-bm)/(2*h))+w*np.einsum('nij,nij->n',bp+bm,bp-bm)/(2*h)
   np.add.at(F[:,ax],i,g);np.add.at(F[:,ax],j,-g)
  return energy,F
