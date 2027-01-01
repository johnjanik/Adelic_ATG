"""Render the response curves and spin stabilization from the computed tables."""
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
c=canvas.Canvas(str(base/"detector.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Proper and joint clock tests")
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



tab=np.genfromtxt(base/'clocks.csv',delimiter=',',names=True)
tab=tab[tab['delta']>0]
x=lambda d:46+418*np.log10(d/.01)/np.log10(50)
y=lambda d:35+(d+16)*8.6
axes("Two-time detection of a hidden input",x,y,[.01,.02,.05,.1,.2,.5],
     [-16,-13,-10,-7,-4],'{:g}',"Input coefficient (log scale)   /   vertical axis is log base 10 of conditional response")
for keyname, color, start, txt in [('joint',teal,46,'Two overlapping pairs'),('pair',red,229,'One pair'),('flag',ink,353,'Flag alone')]:
    key(start,color,txt)
    path(x(tab['delta']),y(np.log10(tab[keyname])),color)
c.showPage()
c.save()
c=canvas.Canvas(str(base/"steady.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Opposite stationary currents from one interaction")
tab=np.genfromtxt(base/'transient.csv',delimiter=',',names=True)
tab=tab[tab['time']<=15]
x=lambda t:46+418*t/15
y=lambda d:90+560*d
axes("A stationary triple from a renewed auxiliary spin",x,y,range(0,16,3),
     [-.1,-.05,0,.05,.1],'{:.2f}',"Time in units of the mean spin lifetime   /   vertical axis is the triple coefficient")
key(46,teal,"Polarization -0.5")
key(216,red,"Polarization +0.5")
key(380,ink,"Equilibrium")
path([46,464],[90,90],ink,1)
path(x(tab['time']),y(tab['negative']),teal)
path(x(tab['time']),y(tab['positive']),red)
c.showPage()
c.save()
