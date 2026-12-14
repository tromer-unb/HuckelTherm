"""Optional native CUDA eigensolver via cuSOLVER; no Python GPU package required.
Only generalized eigenproblem is offloaded. No silent CPU fallback."""
import ctypes as c,ctypes.util,glob,os,numpy as np
P=c.c_void_p;I=c.c_int;Z=c.c_size_t
def lib(name):
 candidates=[ctypes.util.find_library(name),f'lib{name}.so']
 for root in ['/usr/local/cuda/lib64','/usr/local/cuda/targets/x86_64-linux/lib','/usr/lib/x86_64-linux-gnu']+glob.glob('/usr/local/cuda-*/lib64')+glob.glob('/opt/cuda*/lib64'):
  candidates+=sorted(glob.glob(root+f'/lib{name}.so*'))
 for x in candidates:
  if x:
   try:return c.CDLL(x)
   except OSError:pass
 raise RuntimeError(f'CUDA library {name} unavailable')
def setup(L,name,args):
 f=getattr(L,name);f.argtypes=args;f.restype=I;return f
def check(status,where):
 if status:raise RuntimeError(f'{where}: status {status}')
class CudaEigh:
 def __init__(self):
  self.rt=lib('cudart');self.so=lib('cusolver')
  self.malloc=setup(self.rt,'cudaMalloc',[c.POINTER(P),Z])
  self.free=setup(self.rt,'cudaFree',[P]);self.copy=setup(self.rt,'cudaMemcpy',[P,P,Z,I])
  self.handle=P();check(setup(self.so,'cusolverDnCreate',[c.POINTER(P)])(c.byref(self.handle)),'create')
  self.destroy=setup(self.so,'cusolverDnDestroy',[P])
 def __call__(self,H,S,vectors):
  real=not(np.iscomplexobj(H) or np.iscomplexobj(S))
  dtype=np.float64 if real else np.complex128;prefix='Dsygvd' if real else 'Zhegvd'
  A=np.array(H,dtype=dtype,order='F',copy=True);B=np.array(S,dtype=dtype,order='F',copy=True)
  n=len(A);W=np.empty(n,dtype=np.float64);info=np.zeros(1,dtype=np.int32);lw=I()
  buf=setup(self.so,'cusolverDn'+prefix+'_bufferSize',[P,I,I,I,I,P,I,P,I,P,c.POINTER(I)])
  solve=setup(self.so,'cusolverDn'+prefix,[P,I,I,I,I,P,I,P,I,P,P,I,P])
  ptr=[]
  def alloc(nbytes):
   p=P();check(self.malloc(c.byref(p),nbytes),'cudaMalloc');ptr.append(p);return p
  try:
   a,b,w,di=[alloc(x.nbytes) for x in [A,B,W,info]]
   for dp,arr in [(a,A),(b,B)]:check(self.copy(dp,P(arr.ctypes.data),arr.nbytes,1),'H2D')
   args=[self.handle,1,int(vectors),0,n,a,n,b,n,w]
   check(buf(*args,c.byref(lw)),'bufferSize');work=alloc(lw.value*A.itemsize)
   check(solve(*args,work,lw.value,di),'hegvd')
   check(self.copy(P(info.ctypes.data),di,info.nbytes,2),'info')
   if info[0]!=0:raise RuntimeError(f'eigensolver info {info[0]}')
   check(self.copy(P(W.ctypes.data),w,W.nbytes,2),'eigenvalues')
   if vectors:
    check(self.copy(P(A.ctypes.data),a,A.nbytes,2),'eigenvectors');return W,A
   return W
  finally:
   for p in reversed(ptr):self.free(p)
 def close(self):
  if self.handle:self.destroy(self.handle);self.handle=P()
