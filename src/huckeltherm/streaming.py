"""Exact low-memory execution backend for the frozen planar sp2 model.
Per-k assembly, two-pass spectrum/forces (one pass for a single k).
Only execution layout changes; reference overlap and weighted WH unchanged."""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import expit,xlogy
from .reference import EHT
from ._eht.coupling import coupling
from .neighbors import neighbors
class StreamEHT(EHT):
 def __init__(self,*args,solver=None,**kw):
  super().__init__(*args,**kw);assert self.repulsion is None;self.solver=solver
 def evaluate(self,atoms,forces=True,parts=False,bands=False):
  assert not bands and set(atoms.symbols)=={'C'}
  n=len(atoms);no=4*n;sy=np.array(atoms.get_chemical_symbols());eps=np.array([o.energy for o in self.orbs['C']]);ff=coupling(eps,self.K)
  i,j,R,d=neighbors('ijSD',atoms,self.cutoff)
  B=self.blocks(d,sy[i],sy[j]);nq=len(self.q);t=self.smear
  # Assemble directly from neighbor blocks, without dense lattice-image matrices.
  def diag(q,vectors):
   phase=np.exp(2j*np.pi*(R@q))
   real=np.max(abs(phase.imag))<1e-13
   S=np.zeros((no,no),dtype=np.float64 if real else np.complex128,order='F')
   S4=S.reshape(n,4,n,4)
   np.add.at(S4,(i,slice(None),j,slice(None)),B*(phase.real if real else phase)[:,None,None])
   S.flat[::no+1]+=1
   S=(S+S.conj().T)*.5
   H=np.array(S,order='F',copy=True)
   H.reshape(n,4,n,4)[:]*=ff[None,:,None,:]
   H.flat[::no+1]+=np.tile(eps,n)*(1-self.K)
   if self.solver is not None:return self.solver(H,S,vectors)
   return eigh(H,S,eigvals_only=not vectors,overwrite_a=True,overwrite_b=True,check_finite=False)
  saved=diag(self.q[0],True) if forces and nq==1 else None
  E=np.array([saved[0]]) if saved is not None else np.array([diag(q,False) for q in self.q])
  mu=brentq(lambda x:expit((x-E)/t).sum()-sum(self.val[s] for s in sy)*nq/2,E.min()-50*t,E.max()+50*t,xtol=1e-12)
  prob=expit((mu-E)/t);occ=2*prob
  el=(np.sum(occ*E)+2*t*np.sum(xlogy(prob,prob)+xlogy(1-prob,1-prob)))/nq
  rep=self.A*np.sum(B*B)/2;energy=el+rep
  if not forces:return (energy,el,rep) if parts else energy
  D=np.zeros_like(B)
  for k,q in enumerate(self.q):
   ee,C=saved if saved is not None else diag(q,True)
   phase=np.exp(2j*np.pi*(R@q))
   P=(C*occ[k][None,:])@C.conj().T
   block=P.reshape(n,4,n,4)[i,:,j,:]*ff
   del P
   W=(C*(occ[k]*ee)[None,:])@C.conj().T
   block-=W.reshape(n,4,n,4)[i,:,j,:]
   D+=(phase[:,None,None]*block.conj()).real/nq
   del W,block,C
  F=np.zeros((n,3));h=1e-4
  for ax in range(3):
   dp=d.copy();dm=d.copy();dp[:,ax]+=h;dm[:,ax]-=h
   bp=self.blocks(dp,sy[i],sy[j]);bm=self.blocks(dm,sy[i],sy[j])
   g=np.einsum('nij,nij->n',D,(bp-bm)/(2*h))+self.A*np.einsum('nij,nij->n',bp+bm,bp-bm)/(4*h)
   np.add.at(F[:,ax],i,g);np.add.at(F[:,ax],j,-g)
  return energy,F
