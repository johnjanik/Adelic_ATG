"""Draw the register comparison and a bound on the finite carrier."""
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
c.setTitle("Retaining the labels and limiting the memory")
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


label(1,176,"A   Two arithmetic records",11,ink,True,"left")
label(1,160,"Entropy difference in nats, after subtraction",9,gray,False,"left")
x=lambda t:133+235*t
y=lambda s:89+568*s
axis(x(-.4),x(.4),[-.1,-.05,0,.05,.1],y)
a=np.genfromtxt(base/"register.csv",delimiter=",",names=True)
path(x(a["t"]),y(a["difference"]),teal,dots=True)
path(x(a["t"]),y(a["erased"]),red,dots=True)
label(65,126,"Shared label",9,teal,True,"left")
path([82,86],[123,114],teal,.7)
label(160,100,"Erased label",9,red,True,"left")
path([198,206],[98,64],red,.7)
for t in (-.4,-.2,0.,.2,.4):
    label(x(t),19,f"{t:g}")
label(133,3,"Correlation perturbation t")
label(258,176,"B   A rare pulse beyond both cuts",11,ink,True,"left")
label(258,160,"Absolute entropy response in bits",9,gray,False,"left")
u=lambda j:279+19*(j-6)
v=lambda b:32+104*b
axis(279,469,[0,.25,.5,.75,1],v)
a=np.genfromtxt(base/"capacity.csv",delimiter=",",names=True)
a=a[(a["copies"]==1)&(a["t"]<=2**-6)&(a["t"]>=2**-16)]
j=-np.log2(a["t"])
path(u(j),v(a["target_bits"]),teal)
path(u(j),v(a["response_upper_bits"]),red,dots=True)
label(469,141,"Required response",9,teal,True,"right")
label(469,73,"Upper bound with 16 bits",9,red,True,"right")
label(469,62,"at each cut",9,red,True,"right")
for i in (6,8,10,12,14,16):
    label(u(i),19,str(i))
label(374,3,"Rarity in bits, log2(1 / probability)")
c.showPage()
c.save()
