"""Check the 19 bound volumes, their links and printed pages."""
from assemble import *
def check(v):
 p=f.open(dst/name(v));errs=[];s=collections.Counter();cols=collections.Counter()
 def issue(*a):errs.append([v,pg.number+1,*a])
 sizes={}
 for n in range(1,20):
  with f.open(dst/name(n))as doc:sizes[name(n)]=len(doc)
 assert len(p)<=300
 L=json.loads((build/'locations.json').read_text())
 if v>1:
  found={l['page'] for j in range(L[ids(v)[0]][1]-1)for l in p[j].get_links() if l['kind']==1}
  for i in ids(v):
   pg=p[L[i][1]-1]
   if i not in pg.get_text():issue('entry',i)
   if pg.number not in found:issue('contents',i)
 for pg in p:
  for l in pg.get_links():
   if l['kind']==5:
    s['remote']+=1
    if l['file']not in sizes or l['page']<0 or l['page']>=sizes[l['file']]:issue('file link',str(l))
   elif l['kind']in (1,4):
    s['local']+=1
    if l.get('page',-1)<0 or l['page']>=len(p):issue('internal link',str(l))
   elif l['kind']==2:
    s['external']+=1
    if 'book.invalid'in l.get('uri',''):issue('unbound',l.get('uri'))
   else:issue('unknown link',str(l))
  allspans=[q for b in pg.get_text('dict',flags=f.TEXTFLAGS_TEXT)['blocks']for t in b.get('lines',[])for q in t['spans']if q['text'].strip()]
  if len(allspans)<2:issue('blank')
  for a in allspans:
   cols[a['color']]+=1
   x,y,h,w=a['bbox']
   if h>pg.rect.width-5 or x<5 or y<4 or w>pg.rect.height-4:issue('margin',a['text'][:45],int(x),int(h))
  for k in ['??','book.invalid','companion note','research draft','??.','research log','project archive']:
   if k in ''.join(a['text'] for a in allspans):issue('string',k)
 return [len(p),len(p.get_toc()),dict(s),dict(cols),errs]
if __name__=='__main__':
 with cf.ProcessPoolExecutor(max_workers=4)as pool:res=list(pool.map(check,range(1,20)))
 (build/'qa.json').write_text(json.dumps(res,indent=1))
 print('pages',sum(a[0]for a in res),'bookmarks',sum(a[1]for a in res),'links',sum((collections.Counter(a[2])for a in res),collections.Counter()))
 print('colors',sum((collections.Counter(a[3])for a in res),collections.Counter()).most_common(8))
 issues=sum((a[-1]for a in res),[]);print('issues',len(issues),issues[:9])
