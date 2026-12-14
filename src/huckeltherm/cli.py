import argparse,json,sys,numpy as np
from pathlib import Path
from . import __version__
from .model import Model,load_model,structure,classify
def main(argv=None):
 argv=list(sys.argv[1:] if argv is None else argv)
 if argv and argv[0]=='run':
  from .thermal import main as run
  return run(argv[1:])
 p=argparse.ArgumentParser(prog='huckeltherm')
 p.add_argument('--version',action='version',version=__version__)
 sub=p.add_subparsers(dest='cmd',required=True)
 sub.add_parser('models')
 f=sub.add_parser('force');f.add_argument('cif');f.add_argument('--k',type=int,nargs=2,default=[24,24]);f.add_argument('--backend',choices=['stream','reference','cuda'],default='stream');f.add_argument('--out',required=True)
 s=sub.add_parser('classify');s.add_argument('cif')
 sub.add_parser('run',help='CIF -> harmonic IFCs and BTE; use run --help')
 a=p.parse_args(argv)
 if a.cmd=='models':
  for n in ['carbon2d_sp2_v1','carbon2d_sp_sp2_v1']:print(n,json.dumps(load_model(n)))
  return
 b=structure(a.cif);name,coord=classify(b)
 if a.cmd=='classify':print(json.dumps(dict(model=name,coordination=coord)));return
 if min(a.k)<=0:p.error('positive k grid required')
 m=Model(name,tuple(a.k+[1]),a.backend)
 try:e,F=m.evaluate(b)
 finally:m.close()
 o=Path(a.out);o.mkdir(parents=True,exist_ok=False);np.save(o/'forces.npy',F)
 r=dict(model=name,backend=a.backend,k=a.k+[1],atoms=len(b),energy_eV=float(e),max_force_eV_A=float(abs(F).max()),coordination=coord)
 (o/'report.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
if __name__=='__main__':main()
