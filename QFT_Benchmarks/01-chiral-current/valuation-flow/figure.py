"""Numerical finite-time diagnostics and certified measurements."""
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
c=canvas.Canvas(str(base/"valuation.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Distribution of 3-adic valuation steps")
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



tab=np.genfromtxt(base/'distribution.csv',delimiter=',',names=True)
x=lambda d:46+418*(d+55)/110
y=lambda z:34+25*(z+5)
axes("Probability of a valuation step",x,y,range(-50,51,10),
     [-5,-4,-3,-2,-1,0],'{:g}',"Step on either forward arm   /   vertical axis is log base 10 of probability")
for k,color,pos in [('s140',red,46),('s1000',teal,157),('s2960',ink,278)]:
    key(pos,color,'s = '+k[1:])
    use=(abs(tab['step'])<=55)&(tab[k]>=1e-5)
    path(x(tab['step'][use]),y(np.log10(tab[k][use])),color)
c.showPage()
c.save()
c=canvas.Canvas(str(base/"mermin.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("Mermin witness in finite-time numerical tests")
tab=np.genfromtxt(base/'finite.csv',delimiter=',',names=True)
x=lambda t:46+418*np.log(t/50)/np.log(100)
y=lambda z:35+(z-1)*48
axes("Mermin expectation with four block labels",x,y,[50,100,200,500,1000,2000,5000],
     [1,1.5,2,2.5,3,3.5],'{:g}',"Pulse strength s on a log scale   /   events selected before choosing measurement settings")
key(46,teal,"Local filter 0.4")
key(190,ink,"No extra filter")
key(340,red,"Local bound")
path([46,464],[y(2)]*2,red,1)
for name,col in [('filtered_mermin',teal),('mermin',ink)]:
    path(x(tab['s']),y(tab[name]),col)
    for a,b in zip(tab['s'],tab[name]):
        c.circle(x(a),y(b),1.65,stroke=0,fill=1)
c.showPage()
c.save()
