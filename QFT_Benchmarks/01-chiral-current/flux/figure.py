"""Render the scale gaps and stationary signs from the computed tables."""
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
c=canvas.Canvas(str(base/"spacing.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Scale gaps and their reference")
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


tab=np.genfromtxt(base/'gaps.csv',delimiter=',',names=True)
x=lambda i:46+418*(i-6)/14
y=lambda d:33+112*d/.065
axes("When does a gap look like a trace record?",x,y,range(6,21,2),
     [0,.01,.02,.03,.04,.05,.06],'{:.2f}',"log base 2 of N    /    nats per replica")
key(46,teal,"Trace reference, upper bound")
key(267,red,"Arithmetic reference, bounds")
k=np.log2(tab['N'][5:])
path(x(k),y(tab['upper_KL_per_replica'][5:]),teal)
path(x(k),y(tab['lower_psi'][5:]),red,1.2)
path(x(k),y(tab['upper_psi'][5:]),red,1.2)
label(x(17),y(.034)+6,"0.033924",8,red,True)
c.showPage()
c.save()
c=canvas.Canvas(str(base/"directions.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("A stationary signal with either orientation")
tab=np.genfromtxt(base/'signal.csv',delimiter=',',names=True)
x=lambda z:46+418*z/3290
y=lambda d:90+56*d/4
axes("Reversing only the incoming three-record correlation",x,y,
     [0,500,1000,1500,2000,2500,3000],[4,2,0,-2,-4],'{:g}',
     "Pulse strength s    /    shift in active success probability, billionths")
key(46,teal,"Positive correlation")
key(211,red,"Negative correlation")
key(367,ink,"Uncorrelated")
path([46,464],[y(0)]*2,ink,1)
for sign,color in [(1,teal),(-1,red)]:
    path(x(tab['s']),y(sign*tab['active_gain']*1e9),color)
c.showPage()
c.save()
