"""Independent displacement tasks under Open MPI launcher, shared filesystem gather.
No mpi4py required; no distributed diagonalization. Deterministic task IDs."""
import os,sys,json,time,socket,numpy as np
from pathlib import Path
from ase.io import read
from huckeltherm.model import Model
rank=int(os.environ.get('OMPI_COMM_WORLD_RANK','0'));size=int(os.environ.get('OMPI_COMM_WORLD_SIZE','1'))
out=Path(sys.argv[1]);n=int(sys.argv[2]);tasks=int(sys.argv[3])
assert size <= tasks and 24 % n == 0
a=read('examples/structures/graphene.extxyz');a.pbc=[1,1,0];a=a.repeat((n,n,1))
k=24//n;assert k*n==24
m=Model('carbon2d_sp2_v1',(k,k,1),'stream')
t0=time.perf_counter();ids=[];E=[];F=[]
for j in range(rank,tasks,size):
 b=a.copy();rng=np.random.default_rng(2000+j);u=rng.normal(size=b.positions.shape);u-=u.mean(axis=0);b.positions+=.005*u
 e,f=m.evaluate(b);ids.append(j);E.append(e);F.append(f)
np.savez(out/f'rank{rank:04d}.npz',ids=ids,E=E,F=F)
(out/f'rank{rank:04d}.json').write_text(json.dumps(dict(rank=rank,size=size,host=socket.gethostname(),tasks=ids,seconds=time.perf_counter()-t0)))
