"""Reproduce the two plots from the response tables."""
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
c=canvas.Canvas(str(base/"polarization.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Polarization and denominator drift on the four-arm square")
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


def axes(title, x, y, xticks, yticks, fmt, horizontal):
    label(46,180,title,11,ink,True,"left")
    for tick in yticks:
        path([46,464],[y(tick)]*2,line,.6)
        label(40,y(tick)-2.8,fmt.format(tick),8,gray,align='right')
    for tick in xticks:
        label(x(tick),20,str(tick),8)
    label(255,5,horizontal,8,ink)


def key(start,color,txt):
    path([start,start+15],[161]*2,color)
    label(start+19,158,txt,8,color,True,'left')



tab=np.genfromtxt(base/'square.csv',delimiter=',',names=True)
x=lambda s:46+418*s/3290
y=lambda z:90+16*z
axes("Opposite signs on the same square",x,y,[0,500,1000,1500,2000,2500,3000],
     [-3,-1.5,0,1.5,3],'{:g}',"Pulse strength s   /   vertical axis is the mean Y per square, in thousandths")
key(46,teal,"Positive dressing")
key(236,red,"Negative dressing")
path(x(tab['s']),y(1000*tab['y']),teal)
path(x(tab['s']),y(-1000*tab['y']),red)
c.showPage()
c.save()
c=canvas.Canvas(str(base/"transfer.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Polarization transfer with the original pulse")
tab=np.genfromtxt(base/'order.csv',delimiter=',',names=True)
use=(tab['s']>=140)&(tab['s']<=3290)
x=lambda s:46+418*(s-140)/3150
y=lambda d:34+(d+12)*9.35
axes("Seventh-order response and loss from the code",x,y,[140,500,1000,1500,2000,2500,3000],
     [-12,-9,-6,-3,0],'{:g}',"Pulse strength s   /   vertical axis is log base 10 of the indicated number")
key(46,teal,"Order response per unit polarization")
key(285,red,"Probability of leaving the code")
for keyname, color in [('contrast',teal),('leakage',red)]:
    path(x(tab['s'][use]),y(np.log10(tab[keyname][use])),color)
c.showPage()
c.save()
