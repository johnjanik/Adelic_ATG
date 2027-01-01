"""Draw the two separated stress variations and the weight in equation (2)."""
from pathlib import Path
import numpy as np
from reportlab import rl_config
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

from shear_check import sample

rl_config.useA85=0
ink="#142D42"
teal="#066B64"
rust="#9A401B"
grey="#435F72"
c=canvas.Canvas(str(Path(__file__).with_name("stress.pdf")),pagesize=(478,194),invariant=1)
c.setTitle('Two smears and the cut weight')


def label(x,y,s,col=grey,center=True,bold=False):
    c.setFillColor(HexColor(col))
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',10)
    (c.drawCentredString if center else c.drawString)(x,y,s)


def pos(v):
    return 28+85*(v+2)


def line(points,col,width=1):
    p=c.beginPath()
    p.moveTo(*points[0])
    for a,b in points[1:]:
        p.lineTo(a,b)
    c.setLineWidth(width)
    c.setStrokeColor(HexColor(col))
    c.drawPath(p)


x,y,w,f,fp=sample(320)
right=-fp*((1/(y[:,None]-x))@(w*fp))
left=-fp*((1/(x[:,None]-y))@(w*fp))
label(8,182,'First variation of the null energy density',ink,False,True)
label(8,55,'Cut weight in units of 2 pi',ink,False,True)
for a in (0,1):
    c.setDash(2,2)
    line([(pos(a),12),(pos(a),170)],grey,.65)
    c.setDash()
    label(pos(a)+16,161,'a = 0' if a==0 else 'b = 1',ink,True,True)
line([(pos(-2.15),120),(pos(3.15),120)],grey,.65)
for j in (-.2,0.,.2):
    label(10,117+203*j,f"{j:g}")
    line([(19,120+203*j),(23,120+203*j)],grey,.65)
for t,z in ((x,left),(y,right)):
    for part,color in ((np.maximum(0,z),teal),(np.minimum(0,z),rust)):
        line(list(zip(pos(t),120+203*part)),color,1.7)
label(pos(-.55),92,'net negative',rust)
label(pos(1.55),138,'net positive',teal)
line([(pos(-2.15),17),(pos(3.15),17)],grey,.6)
line([(pos(-2.15),17),(pos(0),17),(pos(1),42),(pos(3.15),42)],ink,1.9)
for v in range(-2,4):
    label(pos(v),4,str(v))
label(pos(2),28,'constant',grey)
c.showPage()
c.save()
