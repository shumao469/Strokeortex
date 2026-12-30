import openpyxl
from openpyxl.styles import Font
import string
def add_ranges(c,D):
 wbpath='ppt/embeddings/Workbook12.xlsx'
 wb=openpyxl.load_workbook(io.BytesIO(D[wbpath]))
 sh=wb.active
 ranges=js('verified.json')['range']
 series=c.find('.//'+C+'ser')
 node=et.Element(C+'errBars');series.find(C+'cat').addprevious(node)
 for tag,val in [('errDir','y'),('errBarType','both'),('errValType','cust'),('noEndCap','0')]:
  et.SubElement(node,C+tag,val=val)
 for h,header in zip('CDEF',['Min of 16 draws (%)','Max of 16 draws (%)','Positive offset (pp)','Negative offset (pp)']):
  sh[h+'1']=header;sh[h+'1'].font=Font(name='Arial',size=11,bold=True)
  sh.column_dimensions[h].width=24
 for l,(mn,mx) in enumerate(ranges,2):
  y=sh['B'+str(l)].value
  for h,val in zip('CDEF',[mn,mx,mx-y,y-mn]):
   cell=sh[h+str(l)];cell.value=val;cell.font=Font(name='Arial',size=11);cell.number_format='0.00000000'
 for di,h in [('plus','E'),('minus','F')]:
  ref=et.SubElement(et.SubElement(node,C+di),C+'numRef')
  et.SubElement(ref,C+'f').text=f"'Chart Data'!${h}$2:${h}$11"
  nc=et.SubElement(ref,C+'numCache');et.SubElement(nc,C+'formatCode').text='0.00000000';et.SubElement(nc,C+'ptCount',val='10')
  for j in range(10):et.SubElement(et.SubElement(nc,C+'pt',idx=str(j)),C+'v').text=str(sh[h+str(j+2)].value)
 ln=et.SubElement(et.SubElement(node,C+'spPr'),A+'ln',w='18300')
 et.SubElement(et.SubElement(ln,A+'solidFill'),A+'srgbClr',val='316961')
 sh['A14']='Source: CHOOSE, extended_verified/target_replay/target_draws.csv. Columns C and D span 16 paired sampling draws.'
 sh['A14'].font=Font(name='Arial',size=11)
 dest=io.BytesIO();wb.save(dest);D[wbpath]=dest.getvalue()

