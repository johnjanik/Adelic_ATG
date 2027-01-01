"""Render the autonomous alignment controls from the computed tables."""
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
c=canvas.Canvas(str(base/"experiments.pdf"),pagesize=(480,208),invariant=1)
c.setTitle("Entropy and completion are distinct limits")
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


def grid(left,right,f,values,fmt):
    for z in values:
        path([left,right],[f(z)]*2,line,.6)
        label(left-5,f(z)-3,fmt.format(z),8,gray,align="right")


def caption(l,r,x,values,txt):
    for v in values:
        label(x(v),30,str(v),8)
    label((l+r)/2,8,txt,9,ink,True)


s=np.genfromtxt(base/"limits.csv",delimiter=",",names=True)
label(8,192,"A   Entropy response",11,ink,True,"left")
label(250,192,"B   All opposite pairs cleared",11,ink,True,"left")
label(8,174,"Bits, with a target of 1/6",9,gray,False,"left")
label(250,174,"Probability at long times",9,gray,False,"left")
x=lambda n:36+22.25*(np.log2(n)-2)
y=lambda a:44+1240*(a-.08)
w=lambda a:44+109*a
grid(36,214,y,[.10,.12,.14,.16],"{:.2f}")
grid(282,460,w,[0,.25,.5,.75,1],"{:g}")
for i,tone in ((1,red),(2,teal)):
    data=s[s["power_zero_means_directed"]==i]
    path(x(data["n"]),y(data["response_bits"]),tone,dots=True)
    path(x(data["n"])+246,w(data["probability_complete"]),tone,dots=True)
path([36,214],[y(1/6)]*2,ink,.9)
label(92,135,"1 / N²",9,teal,True)
label(174,85,"1 / N",9,red,True)
label(364,124,"1 / N²",9,teal,True)
label(339,61,"1 / N",9,red,True)
for a in (0,246):
    caption(36+a,214+a,lambda b:x(b)+a,(4,16,64,256,1024),"Bank size N")
c.save()

c=canvas.Canvas(str(base/"information.pdf"),pagesize=(480,186),invariant=1)
c.setTitle("Information required by retained-bank alignment")
s=np.genfromtxt(base/"memory.csv",delimiter=",",names=True)
x=lambda a:40+34*np.log2(a)
y=lambda z:31+122*z
grid(40,448,y,[0,.25,.5,.75,1.],"{:g}")
label(8,171,"Reference information in bits per position",11,ink,True,"left")
path(x(s["n"]),y(s["exact_bits_per_site"]),red,dots=True)
path(x(s["n"]),y(s["mean_bits_per_site"]),teal,dots=True)
path([40,448],[y(s["limiting_mean"][0])]*2,gray,.85)
label(77,136,"Every input",9,red,True,"left")
label(345,82,"Mean retained information",9,teal,True)
label(232,124,"Limit 0.9183",8,gray,True)
for v in (1,4,16,64,256,1024,4096):
    label(x(v),18,str(v),8)
label(244,2,"Bank size N",9,ink,True)
c.save()
