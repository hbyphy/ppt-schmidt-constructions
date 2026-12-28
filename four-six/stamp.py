"""Add running furniture without rasterizing mathematics or link targets."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from pypdf import PdfReader,PdfWriter
from pathlib import Path
from io import BytesIO
root=Path(__file__).resolve().parent
source=PdfReader(root/'tmp/pdfs/main.pdf')
w=PdfWriter(clone_from=source)
n=len(w.pages)
for i,page in enumerate(w.pages,1):
    width,height=map(float,(page.mediabox.width,page.mediabox.height))
    b=BytesIO()
    c=Canvas(b,(width,height),invariant=True)
    c.setTitle("A four-by-six PPT state with minimum Schmidt rank three in both ranges")
    c.setAuthor("")
    x=29*mm
    c.setFont("Helvetica-Bold",8.1)
    c.setFillColor(HexColor("#006D68"))
    c.drawString(x,height-16*mm,"QUANTUM INFORMATION")
    c.setFillColor(HexColor("#425B6B"))
    c.setFont("Helvetica",8.4)
    c.drawRightString(width-x,height-16*mm,"Minimum Schmidt rank in PPT ranges")
    c.setLineWidth(.5)
    c.setStrokeColor(HexColor("#B0C6C6"))
    c.line(x,height-18.7*mm,width-x,height-18.7*mm)
    c.line(x,19.2*mm,width-x,19.2*mm)
    c.setFont("Helvetica",8.2)
    c.drawString(x,14.6*mm,"Research preprint     /     28 December 2026")
    c.setFont("Helvetica-Bold",8.2)
    c.drawRightString(width-x,14.6*mm,f"{i}   /   {n}")
    c.showPage();c.save();b.seek(0)
    page.merge_page(PdfReader(b).pages[0])
out=root/'output/pdf/schmidt-number-four-six.pdf'
out.parent.mkdir(parents=True,exist_ok=True)
w.write(str(out))
check=PdfReader(out)
assert len(check.pages)==len(source.pages)
assert len(check.outline)==len(source.outline)
assert all(len(a.get('/Annots',[]))==len(b.get('/Annots',[])) for a,b in zip(check.pages,source.pages))
print(n,'pages',out.name,'outline',len(check.outline))
