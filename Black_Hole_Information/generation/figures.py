"""Vector figures for the arithmetic generation study. Requires ReportLab."""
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



def curve_plot(file, heading, label1, label2, one, two, axis):
    g = Chart(file, heading, 212)
    def x(t):
        return 33+420*t
    def y(p):
        return 41+125*p
    g.text(33,196,heading,navy,11.5,True)
    for t in (0, .2, .4, .6, .8, 1):
        g.segment(x(0), y(t), x(1), y(t))
        g.segment(x(t), y(0), x(t), y(1))
        g.text(25, y(t)-3, f"{t:g}", grey, 9.5, align="right")
        g.text(x(t), 25, f"{t:g}", grey, 9.5, align="center")
    g.text(x(.5), 6, axis, navy, 10, True, "center")
    for func, color, left, title, dashed in ((two, rust, 222, label2, True),
                                             (one, teal, 33, label1, False)):
        g.curve([(left, 181), (left+18, 181)], color, 2.5, dashed)
        g.text(left+24,178,title,color,10,True)
        g.curve([(x(i/600), y(func(i/600))) for i in range(601)], color, 2.3, dashed)
        g.dot(x(1), y(func(1)), color)
    g.finish()


def cube():
    g = Chart("cube.pdf", "Neutral pairs and the symmetric subspace", 226)
    xs = [48, 176, 304, 432]
    groups = [["000"], ["100", "010", "001"], ["110", "101", "011"], ["111"]]
    y = {w: 145+33*((len(group)-1)/2-j) for group in groups for j,w in enumerate(group)}
    g.text(3,211,"How many pairs have reversed?",navy,11.5,True)
    for i in range(3):
        for a in groups[i]:
            for b in groups[i+1]:
                if sum(k!=l for k,l in zip(a,b)) == 1:
                    g.segment(xs[i],y[a],xs[i+1],y[b],"#93B3B4",1.3)
    for x, group in zip(xs,groups):
        for w in group:
            g.c.setFillColor(HexColor(navy if len(group)==1 else teal))
            g.c.roundRect(x-19,y[w]-10,38,20,5,fill=1,stroke=0)
            g.text(x,y[w]-3.5,w,"#FFFFFF",10,True,"center")
    g.segment(0,88,480,88,grid,.7)
    g.text(4,68,"Equal superposition within each layer",navy,10.5,True)
    for i in range(3):
        g.segment(xs[i],31,xs[i+1],31,blue,1.8)
        g.text(xs[i]+64,39,("√3","2","√3")[i],blue,12,True,"center")
    for i,x in enumerate(xs):
        g.c.setFillColor(HexColor(blue))
        g.c.circle(x,31,13,fill=1,stroke=0)
        g.text(x,27,str(i),"#FFFFFF",11,True,"center")
    g.finish()


def draw():
    install()
    cube()
    def global_limit(u):
        z = cos(pi*u)
        return (1-z)**3*(40*z**3+84*z**2+72*z+29)/50
    def cube_transfer(u):
        return sin(pi*u/2)**6
    def higher(u):
        t = pi*u/2
        return ((7*sin(t)-sin(7*t))/8)**2
    curve_plot("clocks.pdf", "Endpoint probability in the weak-pulse limit",
               "Three specified pairs", "One total occupation",
               cube_transfer, global_limit, "Modular time as a fraction of the first paired transfer")
    curve_plot("width.pdf", "Two delayed transfers with the same terminal operation",
               "Minimum width", "Wider spectrum",
               cube_transfer, higher, "Time as a fraction of the first perfect transfer")


if __name__ == "__main__":
    draw()
