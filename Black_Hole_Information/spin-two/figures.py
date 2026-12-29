"""Vector figures for the stress and spin study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log2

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


def draw(delta,tails,poles):
    install()
    d=Chart("defect.pdf","Cubic symmetry and the force at long range",159)
    d.text(5,145,"Relative cubic discrepancy",navy,11,True)
    d.text(257,145,"Scaled force coefficient",navy,11,True)
    d.segment(241,0,241,157,grid)
    x=lambda s:28+191*s/8
    y=lambda m:31+99*m/1.35
    for tick in [0.,.4,.8,1.2]:
        d.segment(x(0),y(tick),x(8),y(tick))
        d.text(22,y(tick)-3,f"{tick:g}",align="right")
    for s in [0,1,2,4,6,8]:
        d.text(x(s),17,str(s),size=9,align="center")
    d.curve([(x(s),y(a)) for s,a,_ in delta],teal)
    d.text(124,2,"Scaled displacement s",navy,9.5,True,"center")
    d.dot(x(1),y(delta[20][1]),rust)
    d.text(33,64,"0.159",rust,10,True)
    d.segment(x(1),y(delta[20][1])+5,x(1),60,rust,1)
    X=lambda t:282+184*log2(t)/7
    Y=lambda m:31+94*m
    for tick in [0.,.25,.5,.75,1.]:
        d.segment(X(1),Y(tick),X(128),Y(tick))
        d.text(276,Y(tick)-3,f"{tick:g}",size=9,align="right")
    for t in [1,2,4,8,16,32,64,128]:
        d.text(X(t),17,str(t),size=9,align="center")
    d.curve([(X(t),Y(a)) for t,a,_,_ in tails],teal)
    d.curve([(X(t),Y(a)) for t,_,a,_ in tails],rust)
    d.text(427,109,"Total",teal,10,True)
    d.text(363,47,"Projected",rust,10,True)
    d.text(374,2,"Scaled separation t",navy,9.5,True,"center")
    d.finish()

    c=Chart("channels.pdf","Response by polarization",132)
    c.text(4,119,"Pole strength in each polarization",navy,11,True)
    c.segment(10,94,28,94,teal,6)
    c.text(35,91,"Pure tensor",navy,10,True)
    c.segment(10,73,28,73,rust,6)
    c.text(35,70,"Tensor with scalar",navy,10,True)
    c.text(10,44,"Both use the same",grey,9.75)
    c.text(10,31,"static force.",grey,9.75)
    c.text(10,7,"Common shear unit",grey,9.75,True)
    for val in [0,.5,1]:
        c.segment(157,25+78*val,475,25+78*val)
        c.text(150,22+78*val,str(val),size=9,align="right")
    for i,title in enumerate(["Plus","Cross","Trace"]):
        x=204+i*107
        c.text(x,6,title,navy,10,True,"center")
        for j,col in [(0,teal),(2,rust)]:
            h=max(0,poles[j][i+1])
            xm=x+13*(j-1)
            if h<1e-10:
                c.dot(xm,25,col)
            else:
                c.c.setFillColor(HexColor(col))
                c.c.rect(xm-10,25,20,h*78,stroke=0,fill=1)
    c.finish()
