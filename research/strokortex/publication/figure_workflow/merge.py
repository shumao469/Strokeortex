import sys, re, zipfile, json, os,io,copy, posixpath
from lxml import etree as et
from pathlib import Path
orig=zipfile.ZipFile('source.pptx')
new=zipfile.ZipFile(sys.argv[1] if len(sys.argv)>1 else 'literal.pptx')
D={f:orig.read(f) for f in orig.namelist() if not f.endswith('/')}
def xml(e):return et.tostring(e,encoding='UTF-8',xml_declaration=True,standalone=True)
def js(f):return json.loads(Path(f).read_text())
d=js('verified.json')['data']
m=js('meta.json')
C='{http://schemas.openxmlformats.org/drawingml/2006/chart}'
A='{http://schemas.openxmlformats.org/drawingml/2006/main}'
R='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'
P='{http://schemas.openxmlformats.org/presentationml/2006/main}'
exec(Path('range.py').read_text(encoding='utf-8-sig'))
for i in range(3,7):
 rel=et.fromstring(new.read(f'ppt/slides/_rels/slide{i-2}.xml.rels'))
 for r in rel:
  t=r.get('Target')
  if r.get('Type').endswith('chart'):
   j=int(re.search('chart([0-9]+)',t)[1]);k=m['chartOrder'][j-1];num=d[k]['chartId']
   assert int(k[0])==i
   r.set('Target',f'../charts/chart{num}.xml')
  elif r.get('Type').endswith('notesSlide'):r.set('Target',f'../notesSlides/notesSlide{i}.xml')
  else:
   assert r.get('Type').endswith('slideLayout')
   r.set('Target','../slideLayouts/slideLayout6.xml')
 D[f'ppt/slides/_rels/slide{i}.xml.rels']=xml(rel)
 D[f'ppt/notesSlides/notesSlide{i}.xml']=new.read(f'ppt/notesSlides/notesSlide{i-2}.xml')
 e=et.fromstring(new.read(f'ppt/slides/slide{i-2}.xml'))
 for j,sh in enumerate(e.findall('.//'+P+'spTree/*')[2:],2):
  sh.find('.//'+P+'cNvPr').set('id',str(j))
  if sh.find('.//'+P+'cNvPr').get('name')=='Panel heading':
   tg=sh.find('.//'+A+'t');k=tg.text[:1]
   sh.find('.//'+P+'cNvPr').set('name','Panel heading '+k)
   # Keep letters as distinct runs at the size used in the supplied first two figures.
   h=tg.getparent();h2=copy.deepcopy(h);h2.find(A+'t').text=tg.text[1:].strip()
   if i==4 and k=='A':h2.find(A+'t').text='Target identification among supported candidates across batches'
   if i==3 and k=='A':h2.find(A+'t').text='Shared prediction in human brain organoids'
   tg.text=k+'  ';h.find(A+'rPr').set('sz','1650');h.addnext(h2)
 for tc in e.findall('.//'+A+'tc'):
  pr=tc.find(A+'tcPr');pr.set('anchor','ctr')
  for side in ['L','R','T','B']:
   pr.set('mar'+side,'25000')
   ln=pr.find(A+'ln'+side)
   if ln is not None:
    ln.clear();ln.set('w','27000')
    et.SubElement(et.SubElement(ln,A+'solidFill'),A+'srgbClr',val='FFFFFF')
 D[f'ppt/slides/slide{i}.xml']=xml(e)
ct=et.fromstring(D['[Content_Types].xml'])
for j,k in enumerate(m['chartOrder'],1):
 n=d[k]['chartId']
 name=f'ppt/charts/chart{n}.xml'
 c=et.fromstring(new.read(f'ppt/slides/charts/chart{j}.xml'))
 s=m['meta'][k];style=s['style']
 c.find(C+'externalData').set(R+'id','rId1')
 if n==26:
  D['ppt/embeddings/Workbook26.xlsx']=new.read('ppt/embeddings/chart-data-snapshot-009.xlsx')
  D['ppt/charts/_rels/chart26.xml.rels']=D['ppt/charts/_rels/chart9.xml.rels'].replace(b'Workbook9.xlsx',b'Workbook26.xlsx')
  cp=copy.deepcopy(next(o for o in ct if o.get('PartName')=='/ppt/charts/chart9.xml'));cp.set('PartName','/ppt/charts/chart26.xml');ct.append(cp)
  for o in list(ct):
   if o.get('PartName')=='/ppt/embeddings/Workbook9.xlsx':
    cp=copy.deepcopy(o);cp.set('PartName','/ppt/embeddings/Workbook26.xlsx');ct.append(cp)
 def axpath(t):return c.find('.//'+C+t)
 # Preserve the exact original workbook, link its headers and numeric columns.
 for idx,ser in enumerate(c.findall('.//'+C+'ser')):
  col=chr(66+2*idx)
  tx=ser.find(C+'tx');tx.clear()
  sr=et.SubElement(tx,C+'strRef')
  et.SubElement(sr,C+'f').text="'Chart Data'!$"+col+"$1"
  sc=et.SubElement(sr,C+'strCache');et.SubElement(sc,C+'ptCount',val='1')
  et.SubElement(et.SubElement(sc,C+'pt',idx='0'),C+'v').text=d[k]['series'][idx][0]
  if style=='slope' or k=='3C' or (k=='6B' and idx==0):
   dl=ser.find(C+'dLbls')
   node=et.Element(C+'dLbl');et.SubElement(node,C+'idx',val='7' if k=='3C' else ('0' if k=='6B' else '1'))
   for child in dl:
    if child.tag in [C+'numFmt',C+'txPr',C+'dLblPos',C+'showLegendKey',C+'showVal',C+'showCatName',C+'showSerName',C+'showPercent',C+'showBubbleSize']:
     node.append(copy.deepcopy(child))
   node.find(C+'dLblPos').set('val','t' if k=='3C' else 'r')
   dl.insert(0,node)
 if k=='6B':
  # Hide the connecting segment behind the label on the low point by giving this label a white ground.
  dl=c.find('.//'+C+'ser/'+C+'dLbls');sp=et.Element(C+'spPr')
  et.SubElement(et.SubElement(sp,A+'solidFill'),A+'srgbClr',val='FFFFFF')
  dl.find(C+'txPr').addprevious(sp)
 if style=='range':add_ranges(c,D)
 if style in ('stem','pair'):
  lc=axpath('lineChart');el=et.Element(C+('hiLowLines' if style=='pair' else 'dropLines'))
  ln=et.SubElement(et.SubElement(el,C+'spPr'),A+'ln',w=('21590' if style=='pair' else '27100'))
  et.SubElement(et.SubElement(ln,A+'solidFill'),A+'srgbClr',val=('9CACBC' if style=='pair' else ('89A7C8' if k=='4D' else '77B9B0')))
  lc.find(C+'smooth').addprevious(el)
 for elm in c.findall('.//'+C+'valAx/'+C+'scaling'):
  if k=='3D':elm.find(C+'min').set('val','-20')
  if k=='5A':elm.find(C+'min').set('val','-3')
 # skip default gray axis fonts
 for tx in c.findall('.//'+A+'defRPr')+c.findall('.//'+A+'rPr'):
  sf=tx.find(A+'solidFill')
  if sf is not None:sf.clear();et.SubElement(sf,A+'srgbClr',val='000000')
 D[name]=xml(c)
for ix in range(1,9):
 part=f'ppt/charts/chart{ix}.xml'
 # Repair series header links only, preserving all drawing and workbook properties.
 c=et.fromstring(D[part])
 for j,se in enumerate(c.findall('.//'+C+'ser')):
  label=se.find(C+'tx/'+C+'strRef/'+C+'f')
  assert label.text==se.find(C+'tx//'+C+'v').text
  label.text="'Chart Data'!$"+chr(66+j*2)+"$1"
 D[part]=xml(c)
D['[Content_Types].xml']=xml(ct)
with zipfile.ZipFile('candidate.pptx','w',compression=zipfile.ZIP_DEFLATED) as z:
 for n,b in D.items():z.writestr(n,b)
print('built',len(D))

