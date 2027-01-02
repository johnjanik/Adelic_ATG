"""Velocity support illustration and certified response bounds."""
import csv
from pathlib import Path
import reportlab
from reportlab import rl_config
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

for face in ("Vera", "VeraBd"):
    f=Path(reportlab.__file__).parent/"fonts"/(face+".ttf")
    pdfmetrics.registerFont(TTFont(face, str(f)))
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

rl_config.useA85=0
base=Path(__file__).resolve().parent
c=canvas.Canvas(str(base/"fronts.pdf"),pagesize=(480,222),invariant=1)
c.setTitle("Full pulse and rescaled low-energy projections")
ink="#142D42"
teal="#066B64"
red="#9A401B"
gray="#435F72"
line="#CFDDDF"


def label(x,y,s,size=9,color=gray,bold=False,align="center"):
    c.setFont("VeraBd" if bold else "Vera",size)
    c.setFillColor(HexColor(color))
    {"left":c.drawString,"right":c.drawRightString,"center":c.drawCentredString}[align](x,y,s)


def path(xs,ys,color,width=1.6):
    c.setStrokeColor(HexColor(color))
    c.setFillColor(HexColor(color))
    c.setLineWidth(width)
    p=c.beginPath()
    p.moveTo(xs[0],ys[0])
    for x,y in zip(xs[1:],ys[1:]):
        p.lineTo(x,y)
    c.drawPath(p)

def panel(left, name, title, color, fill, rx, ry, dx, dy):
    with open(base/name) as f:
        raw = list(csv.reader(f))[1:]
    pts = [(float(x), float(y)) for x, y in raw]
    mid = left+116
    label(mid,202,title,10.3,ink,True)
    x = lambda v: mid+90*v/rx
    y = lambda v: 110+64*v/ry
    c.setFillColor(HexColor(fill))
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(1.7)
    p = c.beginPath()
    p.moveTo(x(pts[0][0]),y(pts[0][1]))
    for a,b in pts[1:]:
        p.lineTo(x(a),y(b))
    p.close()
    c.drawPath(p,fill=1,stroke=1)
    path([mid-97,mid+97],[110,110],gray,.55)
    path([mid,mid],[38,182],gray,.55)
    for sign in (-1,1):
        path([x(sign*dx)]*2,[106,114],ink,.75)
        path([mid-4,mid+4],[y(sign*dy)]*2,ink,.75)
        label(x(sign*dx),26,'%g'%(sign*dx),8,gray)
        label(mid-9,y(sign*dy)-2.5,'%g'%(sign*dy),8,ink,False,'right')
    label(mid,10,'Prime 3',8.4,gray,True)
    label(mid+7,180,'Prime 7',8.4,gray,True,'left')


panel(5,'outline.csv','Full pulse velocities',teal,'#DDF1E9',.019,.002,.015,.0015)
panel(243,'tangent.csv','Low-energy limit after rescaling',red,'#F8E6D9',.11,.033,.1,.025)
c.showPage()
c.save()
c=canvas.Canvas(str(base/'readings.pdf'),pagesize=(480,175),invariant=1)
c.setTitle('Lower bounds for the long-wavelength phase response')
with open(base/'response.csv') as f:
    rows=list(csv.DictReader(f))[1:]
label(8,155,'Guaranteed imaginary part at scaled delay 20',11,ink,True,'left')
for v in [0,.01,.02,.03]:
    y=35+v*3400
    path([46,465],[y,y],line,.6)
    label(40,y-2.5,'%.2f'%v,8.2,gray,False,'right')
for j,row in enumerate(rows):
    x=85+68*j
    v=float(row['imag_response_lo'])
    c.setFillColor(HexColor(teal))
    c.rect(x-14,35,28,v*3400,fill=1,stroke=0)
    label(x,21,row['period'],8.5,gray)
    label(x,39+v*3400,'%.4f'%(int(v*10000)/10000),8.1,ink,True)
label(245,5,'Measurement period in valuation levels',8.5,gray,True)
c.showPage()
c.save()
