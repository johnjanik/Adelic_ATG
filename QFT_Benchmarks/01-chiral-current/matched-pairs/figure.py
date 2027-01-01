"""Render the matched-pair controls from the computed tables."""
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
c.setTitle("Two tests of arithmetic conservation")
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


def horizontal(x0,x1,y,text):
    path([x0,x1],[y,y],line,.65)
    label(x0-5,y-3,text,8,align="right")


left=np.genfromtxt(base/"rates.csv",names=True,delimiter=",")
right=np.genfromtxt(base/"charges.csv",names=True,delimiter=",")
label(7,191,"A   Occupation sectors",11,ink,True,"left")
label(255,191,"B   Opposite tags",11,ink,True,"left")
label(7,175,"Log rank ratio per block, in bits",9,gray,False,"left")
label(255,175,"Lower bound on trace distance",9,gray,False,"left")
x=lambda n:36+20*np.log2(n)
y=lambda z:44+570*(z-.14)
for v in (.15,.2,.25,.30):
    horizontal(36,216,y(v),f"{v:.2f}")
for v in (1,4,16,64,256):
    label(x(v),30,str(v),8)
path([36,216],[y(left["collective"][0])]*2,red,1.1)
path(x(left["n"]),y(left["finite_log_ratio"]),teal,dots=True)
label(200,78,"limit 0.1699",8,red,True,"right")
label(123,8,"Number of blocks",9,ink,True)
x=lambda n:282+18*np.log2(n)
y=lambda z:44+110*z
for v in (0,.25,.5,.75,1):
    horizontal(282,462,y(v),f"{v:g}")
for v in (1,4,16,64,256,1024):
    label(x(v),30,str(v),8)
for column,color in (("distance_tau",teal),("distance_duplicated_psi",red)):
    path(x(right["n"]),y(right[column]),color,dots=True)
label(292,143,"Uniform",8,teal,True,"left")
label(455,71,"Duplicated arithmetic",8,red,True,"right")
label(370,8,"Number of blocks",9,ink,True)
c.save()

c=canvas.Canvas(str(base/"coverage.pdf"),pagesize=(474,200),invariant=1)
c.setTitle("Where the tenth target record comes from")
label(83,187,"Two mixed matches",11,ink,True)
label(382,187,"Two like matches",11,ink,True)
label(235,186,"Exchange",9,gray,True)
for x in (12,311):
    label(x+29,167,"Levels",8)
    label(x+87,167,"U tags",8)
    label(x+138,167,"Count",8)
for j,(s,d,addr,n,gate) in enumerate([
    ("0000","0000","00","1","fixed"),
    ("1111","1111","all","4","fixed"),
    ("1100","1010","00","1","2 with 3"),
    ("1100","1010","10","1","2 with 3"),
    ("0011","0101","00","1","2 with 3"),
    ("0011","1010","01","1","1 with 4"),
    ("","1010","11","1","missing")]):
    y=148-j*21
    for x,symbol in ((12,s),(311,d)):
        if not symbol:
            continue
        tone=teal if s else red
        c.setFillColor(HexColor("#EDF6F4" if s else "#F9EFE8"))
        c.roundRect(x,y-5,160,18,3,stroke=0,fill=1)
        label(x+29,y,symbol,9,tone,True)
        label(x+87,y,addr,9,ink)
        label(x+138,y,n,9,ink,True)
    if s:
        path([178,206],[y+4]*2,gray,.8)
        path([265,303,299],[y+4,y+4,y+7],gray,.8)
        path([299,303],[y+1,y+4],gray,.8)
    label(235,y+1,gate,8,gray if s else red,not s)
label(12,9,"9 shared records",9,teal,True,"left")
label(470,9,"10 shared records",9,red,True,"right")
c.save()
