from zipfile import ZipFile,ZIP_DEFLATED
from lxml import etree as e
import re,posixpath,io
from openpyxl.utils import get_column_letter
z=ZipFile('suppfixed.pptx')
orig=ZipFile('suppsource.pptx')
with ZipFile('suppfinal.pptx','w',compression=ZIP_DEFLATED) as out:
 for f in z.namelist():
  b=z.read(f)
  if re.fullmatch('ppt/charts/chart[0-9]+.xml',f):
   idx=int(re.search(r'([0-9]+)',f)[1])
   target=e.fromstring(z.read('ppt/charts/_rels/'+f.split('/')[-1]+'.rels'))[0].get('Target')
   fn=posixpath.normpath('ppt/charts/'+target)
   w=ZipFile(io.BytesIO(z.read(fn)))
   cells={cell.get('r'):cell.find('{*}v').text for cell in e.fromstring(w.read('xl/worksheets/sheet1.xml')).findall('.//{*}c') if cell.find('{*}v') is not None}
   root=e.fromstring(b)
   for i,s in enumerate(root.findall('.//{*}ser')):
    for j in [0,1]:
     c=s.find('{*}'+['cat','val'][j])
     if c is None:c=s.find('{*}'+['xVal','yVal'][j])
     if idx in (5,6,7) and i==1 and j==0:
      last=c.findall('.//{*}pt')[-1]
      assert last.get('idx')=='6' and last.find('{*}v').text=='75'
      last.getparent().remove(last);c.find('.//{*}ptCount').set('val','6')
     if c.find('{*}numRef') is None:continue
     for pt in c.findall('.//{*}pt'):
      cell=get_column_letter(2*i+1+j)+str(2+int(pt.get('idx')))
      val=pt.find('{*}v')
      assert abs(float(cells[cell])-float(val.text))<1e-12
      val.text=cells[cell]
   b=e.tostring(root,encoding='utf8',xml_declaration=True,standalone=True).replace(b"encoding='utf8'",b"encoding='UTF-8'")
  out.writestr(f,b)

