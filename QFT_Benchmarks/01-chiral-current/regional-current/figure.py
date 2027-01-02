"""Relational supports and independently certified current lower bounds."""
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
c=canvas.Canvas(str(base/"cuts.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Moving overlapping denominator cuts")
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

def rect(x,y,w,h,color):
    c.setFillColor(HexColor(color))
    c.rect(x,y,w,h,stroke=0,fill=1)


label(6,180,'The reference at seven moves the cuts at three',12,ink,True,'left')
for axis in range(12):
    label(111+31*axis,153,str(axis),8)
label(24,153,'Depth at 3',9,ink,True,'left')
for row, depth in enumerate((1,2,4)):
    y=120-34*row
    label(24,y+7,'Depth at 7 = '+str(depth),8.4,gray,False,'left')
    for i in range(12):
        x=96+31*i
        d=(i-depth)%4
        rect(x,y,30,23,'#F0F4F6')
        if d in (0,1):
            rect(x,y+12,30,11,teal)
            label(x+15,y+14.5,'A',8,'#FFFFFF',True)
        if d in (1,2):
            rect(x,y,30,11,red)
            label(x+15,y+2.5,'B',8,'#FFFFFF',True)
label(9,24,'A contains differences 0 and 1.   B contains 1 and 2.   Both count the shared cell with weight ½.',9,ink,False,'left')
label(9,8,'Differences are taken modulo four. Rows illustrate possible readings, without a prescribed path.',8,gray,False,'left')
c.showPage()
c.save()

c=canvas.Canvas(str(base/"rates.pdf"),pagesize=(480,204),invariant=1)
c.setTitle('Lower bounds with different moving references')
with open(base/'motion.csv') as f:
    rows=list(csv.DictReader(f))
label(5,184,'Certified lower bounds after the frame measurement',11,ink,True,'left')
for t in [0,10,20,30,40,50,60]:
    v=75+5.75*t
    path([v,v],[32,151],line,.65)
    label(v,158,str(t),8)
for i,row in enumerate(rows):
    y=134-24*i
    label(64,y+4,'p = '+row['prime'],9,ink,True,'right')
    for key,dy,col in [('current_lo',9,red),('unwrapped_lo',0,teal)]:
        v=1e6*float(row[key])
        rect(75,y+dy,5.75*v,7,col)
        label(80+5.75*v,y+dy+.7,'%.2f'%(int(v*100)/100),7.5,col,True,'left')
rect(26,10,12,8,red)
label(44,10,'Four-region circulation',8,ink,False,'left')
rect(178,10,12,8,teal)
label(196,10,'Unwrapped current',8,ink,False,'left')
label(467,10,'Scale in millionths of pulse units',8,gray,False,'right')
c.showPage()
c.save()
