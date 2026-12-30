"""Vector figures for the silent detector study. Requires ReportLab."""
import numpy as np
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

navy,grey,teal,rust,blue,grid=("#142D42","#405D70","#046D63","#A33D16","#414F98","#D2DDDF")


def install():
    d=Path("/usr/share/fonts/truetype/liberation")
    if (d/"LiberationSans-Regular.ttf").is_file():
        files=[d/"LiberationSans-Regular.ttf",d/"LiberationSans-Bold.ttf"]
    else:
        d=Path(reportlab.__file__).parent/"fonts"
        files=[d/"Vera.ttf",d/"VeraBd.ttf"]
    for name,path in zip(["Regular","Bold"],files):
        pdfmetrics.registerFont(TTFont(name,str(path)))


class Chart:
    def __init__(self,file,title,height):
        self.c=Canvas(file,pagesize=(480,height),initialFontName="Regular",invariant=1)
        self.c.setTitle(title)


    def text(self,x,y,s,col=grey,size=10,bold=False,align="left"):
        c=self.c
        c.setFillColor(HexColor(col))
        c.setFont("Bold" if bold else "Regular",size)
        method={"left":c.drawString,"right":c.drawRightString,"center":c.drawCentredString}
        method[align](x,y,s)

    def segment(self,x,y,l,r,col=grid,lw=.6):
        c=self.c
        c.setLineWidth(lw)
        c.setStrokeColor(HexColor(col))
        c.line(x,y,l,r)

    def curve(self,xy,col,w=2.25,dashed=False):
        c=self.c
        c.setStrokeColor(HexColor(col))
        path=c.beginPath()
        c.setLineWidth(w)
        c.setLineJoin(1)
        if dashed:
            c.setDash(5,3)
        for i,(x,y) in enumerate(xy):
            (path.lineTo if i else path.moveTo)(x,y)
        c.drawPath(path)
        c.setDash()


    def dot(self,x,y,col):
        self.c.setFillColor(HexColor(col))
        self.c.circle(x,y,3.35,fill=1,stroke=0)

    def finish(self):
        self.c.showPage()
        self.c.save()



def paths():
    g = Chart("paths.pdf", "Two return paths with opposite signs", 195)
    g.text(4, 178, "Two paths cancel before the pointer is read", navy, 12, True)
    g.text(476, 178, "shifts 1 and 2", grey, 10, True, "right")
    nodes = [(44, 89), (220, 141), (220, 37), (436, 89)]
    for i, j, s, sign, col in [(0, 1, 1, "+1", teal), (0, 2, 2, "+1", teal),
                                 (1, 3, 2, "-1", rust), (2, 3, 1, "+1", blue)]:
        x, y = nodes[i]
        a, b = nodes[j]
        g.segment(x, y, a, b, col, 1.65)
        t = (a-x)/2
        h = 1 if 1 in (i, j) else -1
        g.text(x+t, (y+b)/2+16*h-3, f"L{s}    {sign}", col, 10, True, "center")
    for i, (x, y) in enumerate(nodes):
        g.c.setFillColor(HexColor([navy, teal, teal, navy][i]))
        g.c.roundRect(x-23, y-12, 46, 24, 6, fill=1, stroke=0)
        g.text(x, y-3.5, f"{i:03b}", "#FFFFFF", 11, True, "center")
    g.text(44, 61, "start", navy, 10, True, "center")
    g.text(436, 61, "net zero", navy, 10, True, "center")
    g.finish()


def hidden():
    g = Chart("hidden.pdf", "Two silent positions and their relative sign", 195)
    g.text(5, 178, "The same quiet probabilities, different relative signs", navy, 12, True)
    for i, name in enumerate(["No orientation record", "Orientation recorded"]):
        x = 6+248*i
        g.text(x, 151, name, teal if i == 0 else rust, 11, True)
        for j in (0, 1):
            g.text(x, 112-45*j, f"pivot {j}", navy, 10, True)
            for k in (0, 1):
                a, b = x+97+k*79, 116-45*j
                sign = "-" if i and j and k else "+"
                col = rust if sign == "-" else teal
                g.c.setFillColor(HexColor(col))
                g.c.circle(a, b, 15, fill=1, stroke=0)
                g.text(a, b-5, sign, "#FFFFFF", 18, True, "center")
        g.text(x+97, 34, "slot 6", navy, 10, False, "center")
        g.text(x+176, 34, "slot 7", navy, 10, False, "center")
        g.text(x, 8, "Overlap 1" if not i else "Overlap 0", teal if not i else rust, 10, True)
    g.segment(238, 3, 238, 159)
    g.finish()


def clock():
    g = Chart("transfer.pdf", "Clock response with and without a hidden record", 225)
    g.text(4, 208, "Probability of complete reversal in the weak-pulse limit", navy, 11.7, True)
    g.text(4, 186, "Scalar silence", teal, 10.5, True)
    g.text(168, 186, "Silent orientation record", rust, 10.5, True)
    def x(t):
        return 32+423*t/1.5
    def y(p):
        return 39+131*p
    for t in np.arange(7)/4:
        g.segment(x(t), y(0), x(t), y(1))
        g.text(x(t), 23, f"{t:g}", grey, 9.5, align="center")
    for p in np.arange(6)/5:
        g.segment(x(0), y(p), x(1.5), y(p))
        g.text(23, y(p)-3, f"{p:g}", grey, 9.5, align="right")
    g.segment(x(1), y(0), x(1), y(1), navy, 1)
    for k, col in [(1., teal), (.75, rust)]:
        t = np.linspace(0, 1.5, 601)
        g.curve(list(zip(x(t), y(np.sin(np.pi/2*k*t)**6))), col, 2.4, k < 1)
        g.dot(x(1), y(np.sin(np.pi/2*k)**6), col)
    g.text(x(1)-10, y(.622)+2, "0.622", rust, 10, True, "right")
    g.text(240, 5, "Modular time in units of the first ideal transfer", navy, 10, True, "center")
    g.finish()


def draw():
    install()
    paths()
    hidden()
    clock()
