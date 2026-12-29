"""Vector figures for the variational note. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log,log10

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
    def __init__(self,file,title):
        self.c=Canvas(file,pagesize=(480,187),initialFontName="Regular")
        self.c.setTitle(title)
        self.text(3,175,title,navy,11,True)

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

    def key(self,y,col,first,second):
        self.text(333,y,first,col,10.5,True)
        self.text(333,y-13,second,grey,9.25)

    def finish(self):
        self.c.showPage()
        self.c.save()


def draw(strip,area):
    install()
    g=Chart("strip.pdf","The field approaches the predicted jump as the pulse narrows")
    x=lambda w:49+259*(log(w,2)+7)/6
    y=lambda e:35+112*(log10(e)+5.5)/3.2
    for power in [-5,-4,-3]:
        g.segment(49,y(10**power),308,y(10**power))
        g.text(42,y(10**power)-3,f"1e{power}",size=9.5,align="right")
    for k in range(1,8):
        g.text(x(2**-k),18,"1/"+str(2**k),size=9,align="center")
    g.text(49,157,"Maximum error in the Dirac shift",size=9.5)
    g.text(178,2,"Strip width in inverse mass units",size=10,bold=True,align="center")
    g.curve([(x(row[0]),y(row[4])) for row in strip],teal,2.3)
    for row in strip:
        g.c.setFillColor(HexColor(teal))
        g.c.circle(x(row[0]),y(row[4]),3.3,stroke=0,fill=1)
    g.key(139,teal,"Nonlinear solution","72 intervals per axis")
    g.key(92,navy,"Slope near one","Both axes logarithmic")
    g.key(45,rust,"Prime 2","Fixed height 0.6")
    g.finish()

    a=Chart("couplings.pdf","Same vacuum force, different focusing strengths")
    x=lambda val:39+268*val/16
    y=lambda val:29+117*val/2
    for q in [0,.5,1,1.5,2]:
        a.segment(39,y(q),307,y(q),rust if q==1 else grid,1.25 if q==1 else .6)
        a.text(30,y(q)-3,f"{q:g}",size=9.5,align="right")
    for v in [0,2,4,8,12,16]:
        a.text(x(v),15,str(v),size=9.5,align="center")
    a.text(39,156,"Inferred area coupling divided by far coupling",size=9.5)
    a.text(175,1,"Cubic response coefficient",size=10,bold=True,align="center")
    a.curve([(x(0),y(0)),(x(16),y(2))],teal,2.1)
    for row in area:
        if row[1]==100000:
            a.c.setStrokeColor(HexColor(blue))
            a.c.setLineWidth(1.7)
            a.c.setFillColor(HexColor("#FFFFFF"))
            a.c.circle(x(row[0]),y(row[-2]),3.3,stroke=1,fill=1)
    a.key(137,teal,"Predicted ratio","Coefficient divided by 8")
    a.key(91,rust,"Equal strengths","Only at coefficient 8")
    a.key(45,blue,"Matrix calculations","Open circles")
    a.finish()
