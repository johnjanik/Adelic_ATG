"""Render the modular overlap controls from the computed tables."""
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
c=canvas.Canvas(str(base/"experiments.pdf"),pagesize=(480,190),invariant=1)
c.setTitle("Response freedom in two arithmetic models")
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


def axis(l,r,values,fn):
    for v in values:
        path([l,r],[fn(v)]*2,line,.65)
        label(l-5,fn(v)-3,f"{v:g}",align="right")


label(1,176,"A   Same modular agreement",11,ink,True,"left")
label(1,160,"Compensation on the first step, in nats",9,gray,False,"left")
x=lambda t:131+234*t
y=lambda f:89+292*f
axis(37,225,[-.2,-.1,0,.1,.2],y)
a=np.genfromtxt(base/"triple.csv",delimiter=",",names=True,dtype=None,encoding="utf-8")
for r,col in ((0,gray),(1,teal),(2,red)):
    b=a[(a["edge"]=="ab")&(a["power"]==r)]
    path(x(b["t"]),y(b["response"]),col,dots=True)
label(224,126,"Squared counts",8,red,True,"right")
path([149,104],[122,101],red,.7)
label(224,94,"Constant",8,gray,True,"right")
label(41,57,"Reference counts",8,teal,True,"left")
path([127,175],[60,79],teal,.7)
for t in (-.4,-.2,0.,.2,.4):
    label(x(t),18,f"{t:g}")
label(131,3,"Perturbation strength")
label(253,176,"B   Same trace and reference",11,ink,True,"left")
label(253,160,"Change from cut zero, in thousandths of a nat",9,gray,False,"left")
u=lambda t:375+92*t
v=lambda s:89+14.3*s
axis(283,467,[-4,-2,0,2,4],v)
a=np.genfromtxt(base/"corner.csv",delimiter=",",names=True)
for p,col in ((.5,gray),(.8,teal),(.2,red)):
    b=a[a["p"]==p]
    path(u(b["u"]),v((b["excess"]-b["excess"][8])*1000),col,dots=True)
label(402,140,"p = 0.8",8,teal,True)
label(402,39,"p = 0.2",8,red,True)
label(449,94,"p = 0.5",8,gray,True)
for t in (-1,-.5,0.,.5,1):
    label(u(t),18,f"{t:g}")
label(375,3,"Cut coordinate")
c.showPage()
c.save()
