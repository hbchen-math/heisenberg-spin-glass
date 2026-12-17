"""Run with Python 3.11+, PyMuPDF 1.26+, TeX Live. All paths are relative to this file."""
from pathlib import Path
import pymupdf as f
import os,re,sys,subprocess,json,math,concurrent.futures as cf,itertools,collections
root=Path(__file__).resolve().parent
os.chdir(root)
build=root/'build';build.mkdir(exist_ok=True)
dst=build/'volumes';dst.mkdir(exist_ok=True)
title='The Quantum Heisenberg Spin Glass'
db=json.loads(Path('titles.json').read_text()); V={int(k):v for k,v in json.load(open('volumes.json')).items()}
ids=lambda v:[i for k,ids in V[v]['groups']for i in ids]
rom='- I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII XVIII XIX XX XXI XXII'.split()
def name(v):return 'Heisenberg_%02d.pdf'%v
def source(i):return build/'.work'/i/'unit.pdf'
def tex(d,t):
 c=subprocess.run(['pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error',t+'.tex'],cwd=d,capture_output=True)
 if c.returncode:raise ValueError(str(d)+' '+c.stdout.decode(errors='ignore')[-980:])
def P(txt):return txt.replace('–','--').replace('—','---')
def front(v):
 d=build/f'front{v}';d.mkdir(exist_ok=True)
 titlepage=r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}\usepackage{lmodern,microtype,amsmath,amssymb,needspace}
\usepackage[papersize={536pt,755pt},text={450pt,640pt},centering,footskip=27pt]{geometry}
\usepackage[unicode,colorlinks=true,allcolors=blue]{hyperref}
\pagestyle{empty}\setlength\parindent{0pt}\raggedbottom
\newcommand{\dest}[2]{\href{https://book.invalid/#1}{#2}}
\newcommand{\itemref}[3]{\par\noindent\begin{minipage}{\linewidth}\raggedright
\makebox[40pt][l]{\dest{#1}{\sffamily #1}}\parbox[t]{378pt}{\raggedright\dest{#1}{#2}}\hfill\makebox[26pt][r]{\dest{#1}{#3}}\end{minipage}\par\vspace{4pt}}
\newcommand{\gr}[1]{\par\Needspace{58pt}\vspace{5pt}{\bfseries #1}\par\nobreak\vspace{5pt}}
\begin{document}
\begingroup\centering
\vspace*{\stretch{1.55}}
{\fontsize{32}{39}\selectfont\bfseries
 The Quantum\\[3pt]Heisenberg Spin Glass\par}
\vspace{20pt}{\large\scshape Volume ROMAN\par}\vspace{12pt}
{\Large\itshape SUBJECT\par}
\vspace{\stretch{1.1}}
{\Large $\displaystyle H_N=-\frac1{\sqrt N}\sum_{1\le i<j\le N}
 G_{ij}\,\boldsymbol S_i\cdot\boldsymbol S_j$\par}
\vspace{\stretch{1.8}}
{\large 17 December 2026\par}
\vspace*{\stretch{.55}}
\endgroup\clearpage
{\large\scshape Volume ROMAN}\par\medskip
{\LARGE\bfseries SUBJECT\par}\vspace{18pt}
\begingroup\setlength{\parskip}{5pt}LEAD\par\endgroup
\bigskip
\dest{Index}{Index of sections}\hfill\dest{Symbols}{Index of notation}\hfill\dest{Checks}{Numerical certificates}\par
\bigskip{\Large\bfseries Contents\par}\smallskip
""".replace('ROMAN',rom[v]).replace('SUBJECT',P(V[v]['title'])).replace('LEAD',P(V[v]['lead']))
 sizes={}
 for i in ids(v):
  with f.open(source(i))as doc:sizes[i]=len(doc)
 header=3
 for _ in range(4):
  start=header+1;places={};t=titlepage
  for k,group in V[v]['groups']:
   t+=r'\gr{'+P(k)+'}\n'
   for i in group:
    places[i]=[v,start,sizes[i]]
    t+=r'\itemref{'+i+'}{'+P(db[i])+'}{'+str(start)+'}\n';start+=sizes[i]
  t+='\\end{document}\n'
  (d/'front.tex').write_text(t);tex(d,'front')
  with f.open(d/'front.pdf') as p:n=len(p)
  if header==n:break
  header=n
 else:raise ValueError('unstable contents')
 assert start-1<=300,(v,start)
 return places
def atlas(L):
 t=r"""\bookmarksetup{startatroot}
\backchapter{The volumes and their conventions}
\noindent The \hyperref[book:concordance]{index of sections} gives the volume and first page of each lettered section. Within a section, theorem and equation numbers start afresh. Numbered chapters belong to Volume I. The two coupling conventions in the volumes are related by
\[
S^a=\tfrac12\sigma^a,\qquad g=\tfrac14\beta,\qquad
\sum_a S^a_i S^a_j=\tfrac14\sum_a \sigma^a_i \sigma^a_j .
\]
A source or a covariance stated in terms of the marks must be rescaled as well. The covariance of the Pauli marks is four times the covariance in physical units. The normalized trace subtracts $\log 2$ from the pressure per spin.

\bigskip\noindent
\begin{tabularx}{\linewidth}{@{}rX@{}}
\toprule
\textsc{Volume}&\textsc{Subject}\\\midrule
I&\hyperref[ch:01]{Free energy, phase transition and replica geometry}\\[3pt]
"""
 for v,z in V.items():
  t+=rom[v]+'&\\BookPlace{Vol%02d}{%s}'%(v,z['title'])+r'\\[3pt]'+'\n'
 t+=r"""\bottomrule\end{tabularx}
\clearpage
\newcommand{\indexslot}[3]{\BookPlace{#1}{\makebox[93pt][l]{\sffamily #1\hfill\rmfamily #2\hspace{8pt}\makebox[14pt][r]{#3}}}}
"""
 a=sorted(L)
 for j in range(0,len(a),160):
  if j:t+='\\clearpage\n'
  t+=r"""\noindent\small\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llll@{}}\toprule
Section\hfill Vol.\quad p.& Section\hfill Vol.\quad p.& Section\hfill Vol.\quad p.& Section\hfill Vol.\quad p.\\ \midrule
"""
  n=min(160,len(a)-j);nr=(n+3)//4
  for k in range(nr):
   rr=[]
   for c in range(4):
    u=j+k+c*nr
    if u>=len(a):rr.append('');continue
    i=a[u];v,p,_=L[i];rr.append(r'\indexslot{%s}{%s}{%s}'%(i,rom[v],p))
   t+='&'.join(rr)+r'\\[1.6pt]'+'\n'
  t+='\\bottomrule\\end{tabular*}\\normalsize\n'
 directory,entries=t.split(r'\clearpage',1)
 Path('directory.tex').write_text(directory)
 Path('atlas.tex').write_text(r'''\bookmarksetup{startatroot}
\backchapter{Index of sections}\label{book:concordance}
''' +entries)
def prepare():
 with cf.ProcessPoolExecutor(max_workers=5) as pool:
  table={k:v for t in pool.map(front,V) for k,v in t.items()}
 assert set(table)==set(db)
 atlas(table)
 (build/'locations.json').write_text(json.dumps(table,indent=1))
def maintex():
 tex(root,'main')
 subprocess.run(['bibtex','main'],check=True)
 for j in range(3):tex(root,'main')
 s=Path('main.log').read_text(errors='replace')
 if re.search('undefined references|multiply defined|There were undefined|Missing character',s):raise ValueError('Check main.log')
def destinations():
 L=json.loads((build/'locations.json').read_text())
 for v in V:L['Vol%02d'%v]=[v,1,1]
 with f.open('main.pdf')as p:
  names=p.resolve_names()
  L['Checks']=[1,1+names['appendix.A']['page'],1]
  for k in range(1,28):L['Ch%02d'%k]=[1,1+names['chapter.'+str(k)]['page'],1]
  for key,nm in [('Index','Index of sections'),('Symbols','Index of notation')]:
   L[key]=[1,next(j for _,t,j in p.get_toc()if t==nm),1]
 def add(t,start,v,doc):
  for k,m in doc.resolve_names().items():
   a,_,b=k.partition('.')
   if not b or m['page']<0:continue
   if a in ['section','subsection','subsubsection','appendix']:typ='s'
   elif a in ['theorem','proposition','prop','corollary','thm','lemma','lem','definition','claim','fact','example','remark','result','question']:typ='t'
   else:continue
   t1=('Ch'+b.split('.')[0].zfill(2)) if t=='Main' else t
   L[t1+'-'+typ+b]=[v,start+m['page'],1]
 with f.open('main.pdf')as p:add('Main',1,1,p)
 for i in db:
  v,start,_=L[i]
  with f.open(source(i))as p:add(i,start,v,p)
 want=collections.Counter(m[1]for path in list(Path('chapters').glob('*.tex'))+list(Path('sections').glob('*.tex')) for m in re.finditer(r'\\BookPlace\{([A-Za-z\d]+-[st][A-Z0-9.]+)\}',path.read_text()))
 missing={k:n for k,n in want.items()if k not in L}
 for k in missing:L[k]=L[k.split('-')[0]]
 (build/'direct.json').write_text(json.dumps({'addresses':len(want),'references':sum(want.values()),'fallbacks':missing},indent=1))
 (build/'resolved.json').write_text(json.dumps(L))
 return L
def jump(v,area,key,L):
 vol,page,_=L[key]
 if vol==v:return {'kind':f.LINK_GOTO,'from':area,'page':page-1,'to':f.Point(0,0)}
 return {'kind':f.LINK_GOTOR,'from':area,'file':name(vol),'page':page-1,'to':f.Point(0,752)}
prefix='https://book.invalid/'
def replace_a(v,pg,l,L):
 uri=l['uri']
 if not uri.startswith(prefix):return 0
 pg.delete_link(l);pg.insert_link(jump(v,l['from'],uri[len(prefix):],L));return 1
def mainbook(L):
 with f.open('main.pdf')as p:
  n=sum(replace_a(1,pg,l,L) for pg in p for l in pg.get_links()if 'uri'in l)
  assert len(p)<=300
  p.save(dst/name(1),deflate=True,garbage=4,use_objstms=1)
  print('Volume I',len(p),'pages',n,'section links',flush=True)
def mark(pg,v,i,section):
 if not pg.number:return
 num=pg.number+1;left=42;right=pg.rect.width-left
 text='Volume '+rom[v]+'     /     '+section.replace('–','-')
 x=right-f.get_text_length(str(num),fontname='tiro',fontsize=10)
 pg.insert_text((x,31),str(num),fontname='tiro',fontsize=10)
 size=min(9,340/f.get_text_length(text,fontname='tiro',fontsize=1))
 pg.insert_text((left,31),text,fontname='tiro',fontsize=size)
 if i:
  pg.insert_text((right-66,31),i,fontname='helv',fontsize=8,color=(0,0,1))
  pg.insert_link(dict(kind=1,**{'from':f.Rect(right-68,20,right-29,35)},page=1,to=f.Point(0,0)))
 pg.draw_line((left,37),(right,37),width=.32)
def pretty(t):
 return t.replace(r'\beta','beta').replace(r'\sqrt','sqrt').replace('$','').replace('{','(').replace('}',')').replace('~',' ').replace('--','-')
def merge(v):
 L=json.loads((build/'resolved.json').read_text());z=V[v]
 p=f.open();toc=[[1,'Volume '+rom[v]+'. '+z['title'],1],[1,'Contents',2]]
 stat=collections.Counter();pending=[]
 def place(file,i,g):
  start=len(p)
  with f.open(file)as q:
   p.insert_pdf(q,links=False,annots=False,widgets=False)
   if i:
    for level,t,a in q.get_toc():
     if 0<a<=len(q):toc.append([min(2+level,toc[-1][0]+1,6),t,start+a])
   for src in q:
    pg=p[start+src.number];mark(pg,v,i,g)
    for l in src.get_links():
     r=l['from'];k=l['kind'];stat[k]+=1
     if 'uri'in l:
      uri=l['uri']
      if uri.startswith(prefix):new=jump(v,r,uri[len(prefix):],L)
      else:new={'kind':2,'uri':uri,'from':r}
     elif k in (1,4)and 0<=l.get('page',-1)<len(q):
      a=l['page'];y=l.get('to',f.Point(0,0)).y
      y=q[a].rect.height-y if k==4 and y else y
      new={'kind':1,'from':r,'to':f.Point(0,max(0,y-12)),'page':start+a}
     else:
      print('unresolved',i,l,flush=True);continue
     pending.append((pg.number,new))
 place(build/f'front{v}'/'front.pdf',None,z['title'])
 for g,group in z['groups']:
  toc.append([1,g,len(p)+1])
  for i in group:
   a=L[i];assert a[0]==v and len(p)+1==a[1]
   toc.append([2,i+'   '+pretty(db[i]),len(p)+1])
   place(source(i),i,g)
   assert len(p)==a[1]+a[2]-1
 for n,links in itertools.groupby(pending,key=lambda x:x[0]):
  pg=p[n]
  for _,l in links:pg.insert_link(l)
 p.set_metadata({'title':title+'   |   Volume '+rom[v],'subject':z['title']});p.set_toc(toc,collapse=1)
 p.save(dst/name(v),garbage=4,deflate=True,use_objstms=1,compression_effort=6)
 print('Volume',v,len(p),'pages',len(toc),'bookmarks',dict(stat),flush=True)
 p.close()
def books(choose=None):
 L=destinations()
 if not choose or 1 in choose:mainbook(L)
 with cf.ProcessPoolExecutor(max_workers=4)as pool:list(pool.map(merge, [v for v in V if not choose or v in choose]))
if __name__=='__main__':
 if len(sys.argv)==1:
  subprocess.run([sys.executable,'compile.py'],check=True)
  prepare();maintex();books()
 elif sys.argv[1]=='prepare':prepare()
 elif sys.argv[1]=='core':maintex()
 elif sys.argv[1]=='books':books(list(map(int,sys.argv[2:])))
