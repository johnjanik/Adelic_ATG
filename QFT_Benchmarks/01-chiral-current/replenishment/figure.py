"""Render the emitted neutral signals and triangle budgets from the computed tables."""
from pathlib import Path
import numpy as np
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
c=canvas.Canvas(str(base/"experiments.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Sharing a middle arm")
ink="#142D42"
teal="#066B64"
red="#9A401B"
gray="#435F72"
line="#CFDDDF"


def label(x,y,s,size=9,color=gray,bold=False,align="center"):
    c.setFont("VeraBd" if bold else "Vera",size)
    c.setFillColor(HexColor(color))
    {"left":c.drawString,"right":c.drawRightString,"center":c.drawCentredString}[align](x,y,s)


def path(xs,ys,color,width=1.6,dots=False):
    c.setStrokeColor(HexColor(color))
    c.setFillColor(HexColor(color))
    c.setLineWidth(width)
    p=c.beginPath()
    p.moveTo(xs[0],ys[0])
    for x,y in zip(xs[1:],ys[1:]):
        p.lineTo(x,y)
    c.drawPath(p)
    if dots:
        for x,y in zip(xs,ys):
            c.circle(x,y,2,stroke=0,fill=1)


def frame(title, labels, xmax, ymax, ticks, xlabel):
    label(39,182,title,11,ink,True,"left")
    for y in ticks:
        py=32+114*y/ymax
        path([40,465],[py,py],line,.55)
        label(33,py-3,f'{y:g}',8,align="right")
    for x in range(0,xmax+1,500):
        label(40+425*x/xmax,18,f'{x:,}',8)
    label(255,3,xlabel,8,ink)
    for x,txt,color in labels:
        path([x,x+13],[163,163],color,2)
        label(x+18,160,txt,8,color,True,"left")


def curve(x,y,xmax,ymax,color):
    path(40+425*x/xmax,32+114*y/ymax,color,1.8)


table=np.genfromtxt(base/"emission.csv",delimiter=",",names=True)
frame("Two orders of interaction with the same arithmetic arm",
      [(40,"Simultaneous   bright excess",teal),(248,"Sequential   twice the coherence",red)],
      3290,1.6,[0,.4,.8,1.2,1.6],"Pulse strength s    /    unconditioned differences in units of 10^(-10)")
curve(table['s'],table['bright_excess']*1e10,3290,1.6,teal)
curve(table['s'],2*table['coherence']*1e10,3290,1.6,red)
c.showPage()
c.save()
c=canvas.Canvas(str(base/"capacity.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Neutral capacity at finite pulse strength")
table=np.genfromtxt(base/"triangles.csv",delimiter=",",names=True)
frame("Two equally frequent triangle types",
      [(40,"Pulse debit W",ink),(204,"Neutral capacity",teal),(363,"Count constraint",red)],
      4000,32,[0,8,16,24,32],"Pulse strength s    /    thousandths of a nat per conditioned triple")
curve(table['s'],table['debit']*1000,4000,32,ink)
curve(table['s'],table['charge']*1000,4000,32,teal)
for i in range(0,len(table),16):
    path([40+425*table['s'][i]/4000],[32+114*table['counts'][i]*1000/32],red,1,True)
c.showPage()
c.save()
