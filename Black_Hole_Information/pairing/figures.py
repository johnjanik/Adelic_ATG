"""Vector figures for the arithmetic generation study. Requires ReportLab."""
from itertools import permutations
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



def matchings():
    g = Chart("matchings.pdf", "Six matchings for a specified starting word", 213)
    g.text(6, 197, "Six valid matchings for the same word", navy, 12, True)
    g.text(471, 197, "111000", teal, 11, True, "right")
    for i, p in enumerate(permutations(range(3))):
        x = 15+157*(i % 3)
        y = 174-96*(i//3)
        for a, b in enumerate(p):
            g.segment(x+21+42*a, y-7, x+21+42*b, y-49, [teal, blue, rust][a], 1.9)
        for j in range(6):
            u, v = x+21+42*(j%3), y-56*(j//3)
            g.c.setFillColor(HexColor(teal if j < 3 else navy))
            g.c.circle(u, v, 10, fill=1, stroke=0)
            g.text(u, v-3.5, str(j+1), "#FFFFFF", 10, True, "center")
        if i % 3 != 2:
            g.segment(x+141, y+9, x+141, y-65)
    g.segment(10, 98, 470, 98)
    g.finish()


def curves():
    from incidence import dist
    x = .20
    g = Chart("alternatives.pdf", "Different clocks for the same positions", 255)
    g.text(4, 239, "Reaching the complementary word", navy, 12, True)
    g.text(470, 239, "x = 0.20", navy, 10.5, True, "right")

    def plot_x(t):
        return 34+419*t

    def plot_y(p):
        return 40+143*p
    for v in np.arange(6)/5:
        g.segment(plot_x(0), plot_y(v), plot_x(1), plot_y(v))
        g.segment(plot_x(v), plot_y(0), plot_x(v), plot_y(1))
        g.text(24, plot_y(v)-3, f"{v:g}", grey, 9.5, align="right")
        g.text(plot_x(v), 25, f"{v:g}", grey, 9.5, align="center")
    g.text(245, 6, "Modular time as a fraction of the ideal paired transfer time", navy, 10, True, "center")
    D = np.array(dist)
    B = np.array([[(i ^ j).bit_count() for i in range(8)] for j in range(8)])
    plots = [
        (x**B, "Matching retained", teal, 35, 216),
        (x**D, "Total count only", rust, 246, 216),
        (x**B*np.where((B == 1) | (B == 2), 7/13, 1), "Sharp retries", blue, 35, 198),
        (x**D*np.where((D == 1) | (D == 2), 1/3, 1), "Matching forgotten", grey, 246, 198)]
    for i, (M, name, color, a, b) in enumerate(plots):
        ell, W = np.linalg.eigh(M)
        t = np.linspace(0, 1, 601)
        phases = np.exp(-.5j*np.pi*np.outer(np.log(ell)/np.arctanh(x), t))
        p = abs((W[0]*W[-1]) @ phases)**2
        g.curve([(a, b+3), (a+21, b+3)], color, 2.3, i%2)
        g.text(a+27, b, name, color, 10, True)
        g.curve([(plot_x(u), plot_y(z)) for u, z in zip(t, p)], color, 2.25, i%2)
        g.dot(plot_x(1), plot_y(p[-1]), color)
    g.finish()


def draw():
    install()
    matchings()
    curves()
