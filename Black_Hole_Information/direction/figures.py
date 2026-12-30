"""Vector figures for the directional pulse study. Requires ReportLab."""
from math import sin, cos, pi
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



def draw():
    install()
    g = Chart("paired.pdf", "The synchronized product retains direction", 205)
    g.text(5, 190, "One-copy means change sign", navy, 11.2, True)
    g.text(251, 190, "Their product retains the sign", navy, 11.2, True)
    samples = [j/500 for j in range(501)]
    for panel, (left, low, high, ticks) in enumerate([
            (34, -1, 1, [-1, -.5, 0, .5, 1]), (282, 0, .2, [0, .05, .1, .15, .2])]):
        def x(t):
            return left+186*t
        def y(t):
            return 40+112*(t-low)/(high-low)
        for t in (0, .25, .5, .75, 1):
            g.segment(x(t), y(low), x(t), y(high))
            g.text(x(t), 25, f"{t:g}", grey, 9, align="center")
        for t in ticks:
            g.segment(x(0), y(t), x(1), y(t), grey if t == 0 else grid)
            g.text(left-7, y(t)-3, f"{t:g}", grey, 9, align="right")
        g.text(x(.5), 6, "Fraction of the transfer time", navy, 10, True, "center")

        def endpoint(u):
            return cos(pi*u)*(1-.25*sin(pi*u)**2)
        def middle(u):
            return .75*cos(pi*u)*sin(pi*u)**2
        if not panel:
            g.segment(10, 172, 23, 172, blue, 2.4)
            g.text(28, 169, "Endpoint X / r", blue, 9.6, True)
            g.segment(127, 172, 140, 172, teal, 2.4)
            g.text(145, 169, "Middle Y / r", teal, 9.6, True)
            g.curve([(x(u), y(endpoint(u))) for u in samples], blue)
            g.curve([(x(u), y(middle(u))) for u in samples], teal, 2.4)
        else:
            g.segment(254, 172, 267, 172, rust, 2.4)
            g.text(272, 169, "Product / r²", rust, 9.6, True)
            g.segment(364, 172, 377, 172, blue, 1.3)
            g.text(382, 169, "Mean 21 / 256", blue, 9.6, True)
            g.curve([(x(u), y(endpoint(u)*middle(u))) for u in samples], rust)
            g.curve([(x(0), y(21/256)), (x(1), y(21/256))], blue, 1.4, True)
    g.finish()

    g = Chart("disturbance.pdf", "Cost of keeping a projective outcome", 199)

    def x(t):
        return 33+420*t
    def y(t):
        return 40+117*t/.25

    g.text(33, 183, "Minimum endpoint error after a sharp read of 01", navy, 11, True)
    for t in (0, .25, .5, .75, 1):
        g.segment(x(t), y(0), x(t), y(.25))
        g.text(x(t), 25, f"{t:g}", grey, 9, align="center")
    for t in (0, .05, .1, .15, .2, .25):
        g.segment(x(0), y(t), x(1), y(t))
        g.text(26, y(t)-3, f"{100*t:g}%", grey, 9, align="right")
    g.text(x(.5), 6, "Fraction of the transfer time", navy, 10, True, "center")
    for f, color, label, start in ((0, rust, "Seven labels", 290), (1, teal, "Reversal", 390)):
        g.segment(start-4, 169, start+10, 169, color, 2)
        g.text(start+15, 166, label, color, 9, True)
        def loss(t):
            p = .75*sin(pi*t)**2
            d = f*p*cos(pi*t)
            return (2-abs(d)-(4*(1-p)+d*d)**.5)/4
        g.curve([(x(u), y(loss(u))) for u in samples], color, 2.3, f == 0)
    g.finish()


if __name__ == "__main__":
    draw()
