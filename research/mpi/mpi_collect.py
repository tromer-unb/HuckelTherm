import sys,json,numpy as np
from pathlib import Path
p=Path(sys.argv[1]);size=int(sys.argv[2]);tasks=int(sys.argv[3]);wall=float(sys.argv[4])
rows=[json.loads((p/f'rank{i:04d}.json').read_text()) for i in range(size)]
data=[np.load(p/f'rank{i:04d}.npz') for i in range(size)]
ids=np.concatenate([z['ids'] for z in data]);order=np.argsort(ids);assert np.array_equal(ids[order],np.arange(tasks))
E=np.concatenate([z['E'] for z in data])[order];F=np.concatenate([z['F'] for z in data])[order]
np.savez(p/'combined.npz',energy=E,forces=F)
r=dict(status='complete',ranks=size,tasks=tasks,wall_seconds=wall,hosts=sorted(set(x['host'] for x in rows)),rank_details=rows)
ref=p.parent/'mpi_1'/'combined.npz'
if ref.exists():
 z=np.load(ref);r['energy_max_error_eV']=float(abs(E-z['energy']).max());r['force_max_error_eV_A']=float(abs(F-z['forces']).max())
(p/'report.json').write_text(json.dumps(r,indent=2));print(r)
