"""Vector figures for the modular response note. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import pi, log, exp, sqrt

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


def draw(pulses,tails):
    install()
    a=Chart("pulse.pdf","Moving the cut through a unit-energy pulse")
    x=lambda s:36+141*(s+.5)
    y=lambda s:32+(s+1)*61
    a.c.setFillColor(HexColor("#F0F6F5"))
    a.c.rect(x(0),y(-1),141,122,stroke=0,fill=1)
    for n in [-1,-.5,0,.5,1]:
        a.segment(36,y(n),318,y(n),grey if n==0 else grid)
        a.text(29,y(n)-3,f"{n:g}",size=9,align="right")
    for u in [-.5,0,.5,1,1.5]:
        a.text(x(u),18,f"{u:g}",size=9,align="center")
    a.text(176,3,"Cut coordinate a",size=10,bold=True,align="center")
    a.curve([(x(c),y(d/(2*pi))) for c,_,d,_,_ in pulses],teal,3)
    a.curve([(x(c),y(k/(2*pi))) for c,_,_,k,_ in pulses],rust,1.6,True)
    a.key(145,teal,"Relative entropy / (2 pi)","Right of the cut only")
    a.key(103,rust,"Full mean / (2 pi)","Signed across the cut")
    a.key(61,navy,"Shaded interval","Support of the pulse")
    a.finish()

    g=Chart("response.pdf","Identical horizon data allow different static responses")
    x=lambda r:39+273*log(r/.25,2)/8
    y=lambda q:32+121*q
    for n in [0,.25,.5,.75,1]:
        g.segment(39,y(n),312,y(n))
        g.text(33,y(n)-3,f"{n:g}",size=9,align="right")
    for u in [.25,.5,1,2,4,8,16,32,64]:
        g.text(x(u),18,f"{u:g}",size=9,align="center")
    g.text(176,3,"Separation R on a logarithmic scale",size=9.6,bold=True,align="center")
    # Closed-form integrals of the three-cell example, cells 1 and 2.
    a=2/sqrt(3)
    factors=[1,(1+2*a)*(1-a),(1+2*a)*(1-a),(1-a)**2]
    def k(R,L):
        edges=[exp(-L*R*sqrt(i/4)) for i in range(5)]
        return sum(b*(e-f) for b,e,f in zip(factors,edges,edges[1:]))/L**2
    def gap(R):
        return R*(exp(-R)/2-exp(-2*R)/4)
    for row in tails:
        assert abs(k(row[0],1)-row[1])<1.e-10
        assert abs(k(row[0],2)-row[2])<1.e-10
        assert abs(gap(row[0])-row[3])<1.e-10
    for formula,col in [(lambda r:k(r,1),teal),(lambda r:k(r,2),blue),(gap,rust)]:
        rs=[.25*2**(i/50) for i in range(401)]
        g.curve([(x(r),y(formula(r))) for r in rs],col,2.15)
    g.key(145,teal,"Continuum, scale 1","Limiting coefficient 1")
    g.key(104,blue,"Continuum, scale 2","Limiting coefficient 1/4")
    g.key(63,rust,"Two positive masses","Limiting coefficient 0")
    g.text(38,160,"R times the static kernel between two distinct cells",size=9)
    g.finish()
