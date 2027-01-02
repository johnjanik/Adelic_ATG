"""Reproduce the two numerical panels in the study."""
import csv
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from math import pi
import reportlab
from pathlib import Path
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(Path(reportlab.__file__).parent/"fonts"/(face+".ttf"))))

ink, teal, rust, slate, line, mist = "#142D42", "#066B64", "#A2441E", "#45607C", "#CEDCD9", "#E7F4EF"
W = 550


def start(name, h):
    global c
    c = canvas.Canvas(name+".pdf", pagesize=(W, h), invariant=1)
    c.setTitle(name.capitalize())
    c.setLineCap(1)


def text(x, y, label, size=11, colour=ink, anchor="center", bold=False):
    c.setFillColor(HexColor(colour))
    c.setFont("VeraBd" if bold else "Vera", size)
    {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[anchor](x, y, label)


def edge(x, y, u, v, color=line, width=1):
    c.setLineWidth(width)
    c.setStrokeColor(HexColor(color))
    c.line(x, y, u, v)


def dot(x, y, r, color):
    c.setFillColor(HexColor(color))
    c.circle(x, y, r, fill=1, stroke=0)



def read(name):
    with open(name+".csv") as file:
        return [[float(x) for x in row] for row in list(csv.reader(file))[1:]]


def gap():
    start("gap",192)
    text(9,176,"Longitudinal response of the common records",12,ink,"left",True)
    X = lambda t: 59+230*t
    Y = lambda p: 43+321*(p+.36)
    for val in [-.3,-.2,-.1,0]:
        edge(59,Y(val),519,Y(val),line if val else ink)
        text(49,Y(val)-3,str(val),10,slate,"right")
    data = read("averages")
    for r in data:
        edge(X(r[0]),Y(r[1]),X(r[0]),Y(r[2]),"#BBDEDA",4)
    for r,s in zip(data,data[1:]):
        for i in [1,2]:
            edge(X(r[0]),Y(r[i]),X(s[0]),Y(s[i]),teal,1.4)
    for i in range(5):
        text(X(i/2),24,str(i/2),10,slate)
    text(275,5,"Magnitude of the two visible path amplitudes combined",10,ink)
    edge(58,Y(-.13),520,Y(-.13),rust,1.25)
    text(65,Y(-.13)+5,"Proved upper bound   −0.13",10,rust,"left",True)
    text(72,68,"Sampled range",10,teal,"left",True)
    c.save()


def turns():
    start("turns",213)
    text(8,195,"Two orientations at the same crossing",12,ink,"left",True)
    data = read("winding")
    for i,cx,clr,desc in [(1,137,teal,"First rule  ·  +1 turn"),(3,413,rust,"Second rule  ·  −1 turn")]:
        X = lambda v: cx+4650*v[i]
        Y = lambda v: 104+4650*v[i+1]
        edge(cx-100,104,cx+100,104)
        edge(cx,25,cx,183)
        dot(cx,104,2.6,ink)
        for r,s in zip(data,data[1:]):
            edge(X(r),Y(r),X(s),Y(s),clr,2)
        dot(X(data[0]),Y(data[0]),4,clr)
        for j in (28,118):
            r,s = data[j],data[j+1]
            u,v = X(s)-X(r),Y(s)-Y(r)
            norm = (u*u+v*v)**.5
            for t in [-1,1]:
                edge(X(s),Y(s),X(s)-(8*u+t*5*v)/norm,Y(s)-(8*v-t*5*u)/norm,clr,2)
        text(cx,7,desc,11,clr,bold=True)
    c.save()


if __name__=="__main__":
    gap()
    turns()
