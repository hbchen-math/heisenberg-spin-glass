from pathlib import Path
import sys,subprocess,json,hashlib,argparse,concurrent.futures as cf,shutil,re,time,os
import pymupdf as fitz
base=Path(__file__).resolve().parent
lib=base/'sections';out=base/'build'
out.mkdir(exist_ok=True)
scratch=out/'.work';scratch.mkdir(exist_ok=True)
def run(z):
 d=scratch/z['id'];d.mkdir(exist_ok=True)
 s=lib/z['file']
 assert hashlib.sha256(s.read_bytes()).hexdigest()==z['sha256']
 if (d/'final').exists() and (d/'final').read_text()==z['sha256']:return z['id']
 shutil.copyfile(s,d/'unit.tex')
 for j in range(4):
  p=subprocess.run(['pdflatex','-halt-on-error','-interaction=nonstopmode','-no-shell-escape']+(['-draftmode'] if j==0 else [])+['unit.tex'],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
  log=(d/'unit.log').read_text(errors='replace') if (d/'unit.log').exists() else ''
  if p.returncode!=0: 
   print('TeX error',z['id'],p.stdout.decode('utf-8','ignore')[-300:],flush=True)
   return None
  if j>=1 and not re.search(r'(?:There were undefined|Rerun to get cross-references right|undefined references|Citation .+ undefined|Reference .+ undefined)',log):break
 else:
  print('Check references',z['id'],flush=True);return None
 (d/'final').write_text(z['sha256'])
 return z['id']
def job(i):
 return run(dict(id=i,file=i+'.tex',sha256=hashlib.sha256((lib/(i+'.tex')).read_bytes()).hexdigest()))
if __name__=='__main__':
 ns=sys.argv[1:] or list(json.load(open(base/'titles.json')))
 with cf.ThreadPoolExecutor(int(os.getenv('JOBS','6'))) as ex:
  failed=[k for k,v in zip(ns,ex.map(job,ns))if not v]
 print('failed',failed,flush=True)
 if failed:sys.exit(1)
