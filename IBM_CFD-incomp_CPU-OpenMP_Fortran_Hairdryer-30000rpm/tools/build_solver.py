"""Build all supplied Fortran sources in a fresh directory; never reuse objects."""
from pathlib import Path
import argparse,subprocess,os,re,shutil,json,hashlib,datetime
ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
ap.add_argument('--compiler',default='gfortran');a=ap.parse_args()
a.compiler=shutil.which(a.compiler) or a.compiler
a.output.mkdir(parents=True,exist_ok=False)
sources=sorted(a.source.glob('*.f90'));provided={};uses={}
for p in sources:
 s=p.read_text();shutil.copy2(p,a.output/p.name)
 for name in re.findall(r'^\s*module\s+(\w+)\s*$',s,re.M|re.I):provided[name.lower()]=p.name
 uses[p.name]={n.lower() for n in re.findall(r'^\s*use\s+(\w+)',s,re.M|re.I)}
pending=set(uses);order=[];done=set()
while pending:
 ready=sorted(n for n in pending if all(provided[d] in done or provided[d]==n for d in uses[n] if d in provided))
 if not ready:raise RuntimeError(f'Module dependency cycle: {pending}')
 order+=ready;done.update(ready);pending.difference_update(ready)
flags=['-std=legacy','-fopenmp','-fdefault-integer-8','-fdefault-real-8','-fdefault-double-8','-ffree-line-length-none','-O2','-fmax-stack-var-size=1048576']
env=os.environ.copy();env['PATH']=str(Path(a.compiler).parent)+os.pathsep+env['PATH']
with (a.output/'build.log').open('w') as log:
 for n in order:subprocess.run([a.compiler,*flags,'-c',n,'-o',Path(n).with_suffix('.o').name],cwd=a.output,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
 link=[a.compiler,'-fopenmp']+(['-Wl,--stack,268435456'] if os.name=='nt' else [])+[Path(n).with_suffix('.o').name for n in order]+['-o','lica_adaptive.exe']
 subprocess.run(link,cwd=a.output,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
receipt={'created':datetime.datetime.now().astimezone().isoformat(),'all_sources_compiled':True,'order':order,'flags':flags,'source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},'binary_sha256':hashlib.sha256((a.output/'lica_adaptive.exe').read_bytes()).hexdigest()}
(a.output/'build_receipt.json').write_text(json.dumps(receipt,indent=2));print(a.output/'lica_adaptive.exe')
