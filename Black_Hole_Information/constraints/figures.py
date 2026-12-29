"""Vector figures for the constraint and radiation study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log10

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
        self.c=Canvas(file,pagesize=(480,height),initialFontName="Regular")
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


def draw(series,bands):
    install()
    c=Chart("cancellation.pdf","Two tests of the instantaneous signal",150)
    c.text(5,136,"Weight for a uniform mismatch",navy,11,True)
    c.text(255,136,"Fraction for an upper-band mismatch",navy,11,True)
    c.segment(241,0,241,146)
    x=lambda t:37+186*t/48
    y=lambda v:31+91*(log10(v)+7.2)/7.2
    for i in [0,-2,-4,-6]:
        c.segment(x(0),y(10**i),x(48),y(10**i))
        c.text(31,y(10**i)-3,'1' if i==0 else '1e'+str(i),align="right",size=9)
    c.curve([(x(t),y(w)) for t,w,f in series],teal)
    X=lambda t:284+181*t/48
    Y=lambda f:31+91*f/.5
    for i in [0,.1,.2,.3,.4,.5]:
        c.segment(X(0),Y(i),X(48),Y(i))
        c.text(277,Y(i)-3,f"{i:.0%}",size=9,align="right")
    c.curve([(X(t),Y(f)) for t,w,f in series],rust)
    for func in [x,X]:
        for t in [0,8,16,24,32,40,48]:
            c.text(func(t),17,str(t),size=9,align="center")
        c.text(func(24),3,"Scaled separation t",navy,9.5,True,"center")
    c.dot(X(16),Y(series[64][2]),rust)
    c.text(X(16)+8,48,"4.96% at t = 16",rust,9.5,True)
    c.finish()

    g=Chart("profiles.pdf","Contact ratio of tensor and mixed models",165)
    g.text(5,152,"Tensor fraction in the measured contact",navy,11,True)
    x=lambda d:36+246*d
    y=lambda a:30+102*a
    for i in [0,.25,.5,.75,1]:
        g.segment(x(0),y(i),x(1),y(i))
        g.text(29,y(i)-3,f"{i:g}",align="right",size=9)
        g.text(x(i),16,f"{i:g}",size=9,align="center")
    g.text(159,2,"Upper height of normalized probe d",navy,9.75,True,"center")
    for c,col in [(1.,navy),(.75,blue),(.5,teal),(.25,rust)]:
        pts=[(x(d),y(f)) for k,d,f in bands if k==c]
        g.curve(pts,col,2)
        g.dot(*pts[-1],col)
    g.text(302,128,"At full height  (d = 1)",navy,10.5,True)
    for i,(c,col) in enumerate([(1.,navy),(.75,blue),(.5,teal),(.25,rust)]):
        Y=104-19*i
        g.segment(302,Y+3,319,Y+3,col,2.8)
        g.text(324,Y,f"c = {c:g}",col,10,True)
        g.text(460,Y,f"{c*c:.2%}",col,10,True,"right")
    g.text(302,26,"The static response is identical",grey,9.25)
    g.text(302,14,"for all four choices.",grey,9.25)
    g.finish()
