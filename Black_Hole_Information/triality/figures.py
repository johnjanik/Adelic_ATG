"""Vector figures for the triality study. Requires ReportLab."""
import numpy as np
from pathlib import Path
from math import log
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



def fano():
    g = Chart("fano.pdf", "An octonion table with a marked quaternion line", 222)
    p = {1:(121,199), 2:(19,22), 4:(223,22), 3:(70,110.5),
         5:(172,110.5), 6:(121,22), 7:(121,81)}
    g.c.setStrokeColor(HexColor('#7996A6'))
    g.c.setLineWidth(1.25)
    g.c.circle(121,81,59,fill=0,stroke=1)
    for i,j in [(1,2),(1,4),(2,4),(2,5),(3,4),(1,6)]:
        g.segment(*p[i],*p[j],rust if j==6 else '#7996A6', 3 if j==6 else 1.25)
    for i,(x,y) in p.items():
        g.c.setFillColor(HexColor(rust if i==1 else teal if i<6 else navy))
        g.c.circle(x,y,11,fill=1,stroke=0)
        g.text(x,y-4,str(i),'#FFFFFF',11,True,'center')
    g.text(250,182,"Five observed shifts",navy,13,True)
    for y,i,s in [(151,teal,"Other active axes   2, 3, 4, 5"),
                  (128,rust,"Distinguished active axis   1"),
                  (105,navy,"Recovered plane   6, 7")]:
        g.dot(254,y,i)
        g.text(266,y-3,s,i,10,True)
    g.text(250,65,"The vertical line gives the three",grey,11)
    g.text(250,49,"imaginary units of the selected",grey,11)
    g.text(250,33,"quaternion subalgebra.",grey,11)
    g.finish()


def spectra():
    g = Chart("spectra.pdf","Two amplitude clocks and an operator clock",190)
    g.text(3,172,"Frequencies in units of the common exchange rate",navy,12,True)
    for t, color, lab, data in [(103,teal,"Amplitude",[-3,-1,-1,-1,1,1,1,3]),
                                (35,rust,"Operator",[-2,-2,-2,0,0,2,2,2])]:
        g.text(3,t+10,lab,color,11,True)
        g.segment(97,t-5,473,t-5,"#BCCDD4",1)
        for i in range(-3,4):
            x=285+57*i
            if t==35:
                g.text(x,8,str(i),grey,10,False,"center")
            for j in range(data.count(i)):
                g.c.setFillColor(HexColor(color))
                g.c.circle(x,t+4+15*j,6.1,stroke=0,fill=1)
    g.text(477,173,"one dot per mode",grey,9,False,"right")
    g.finish()


def tradeoff():
    from statistic import entropy
    g = Chart("tradeoff.pdf","Entropy retained with partner information",210)
    g.text(2,192,"Fraction of the input relative entropy",navy,12,True)
    g.text(476,192,"six records",grey,10,True,"right")
    def xy(x,y):
        return 32+422*x, 36+119*y
    for x in [0.,.2,.4,.6,.8,1.]:
        g.segment(*xy(x,0),*xy(x,1),"#D2DDDF",.6)
        g.text(xy(x,0)[0],20,f"{x:g}",grey,9,False,"center")
    for y in [0.,.25,.5,.75,1.]:
        g.segment(*xy(0,y),*xy(1,y),"#D2DDDF",.6)
        g.text(24,xy(0,y)[1]-3,f"{y:g}",grey,9,False,"right")
    X = np.linspace(0,1,601)
    vals = [1/3 if x==0 else 1. if x==1 else x*log((1+x)/(1-x))/entropy(3,x) for x in X]
    for offset, color, label, xpos in [(0,teal,"Hit alone",14),(1,blue,"Full flag, clean silence",116),
                                       (2,rust,"Full flag, perfect leak",301)]:
        g.segment(xpos,173,xpos+18,173,color,2)
        g.text(xpos+23,170,label,color,10,True)
        g.curve([xy(x,[y,.25+.75*y,.75*y][offset]) for x,y in zip(X,vals)],color,2.1)
    g.text(245,2,"Coherence x     /     silence probability 1/4",navy,10,True,"center")
    g.finish()


def detuning():
    g = Chart("detuning.pdf","Distance to the closest octonion derivation",198)
    g.text(2,180,"Minimum frequency correction / largest frequency",navy,12,True)
    def xy(x,y):
        return 34+420*x, 35+314*y
    for x in [0.,.2,.4,.6,.8,1.]:
        g.segment(*xy(x,0),*xy(x,.4),"#D2DDDF",.6)
        g.text(xy(x,0)[0],20,f"{x:g}",grey,9,False,"center")
    for y in [0.,.1,.2,.3,.4]:
        g.segment(*xy(0,y),*xy(1,y),"#D2DDDF",.6)
        g.text(27,xy(0,y)[1]-3,str(round(y*100))+"%",grey,9,False,"right")
    dots = []
    for x in np.linspace(0,1,1001):
        a=1+4*x+x*x
        b=1+9*x+9*x*x+x**3
        y=0 if x==0 else 1/3 if x==1 else log(a*a/((1-x)*b))/(3*log(b/((1-x)*a)))
        dots.append(xy(x,y))
    g.curve(dots,teal,2.4)
    g.text(239,2,"Coherence x",navy,10,True,"center")
    g.dot(*xy(.2,.12593275),rust)
    g.text(116,96,"12.59% at x = 0.2",rust,10,True)
    g.finish()


if __name__ == '__main__':
    install()
    fano()
    spectra()
    tradeoff()
    detuning()
