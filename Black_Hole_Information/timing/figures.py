"""Vector figures for the timing-sector study. Requires ReportLab."""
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
    g=Chart("collective.pdf", "Stationary trace distance lower bound for a lost exchange", 172)
    x=lambda t:38+68*t
    y=lambda z:39+106*z/.25
    for tick in (0,.05,.1,.15,.2,.25):
        g.segment(x(0),y(tick),x(6),y(tick),grid)
        g.text(30,y(tick)-3,f"{tick:g}",grey,9.5,align="right")
    for k, tick in enumerate(("0.001","0.01","0.1","1","10","100","1000")):
        g.segment(x(k),y(0),x(k),y(.25),grid)
        g.text(x(k),23,tick,grey,9.5,align="center")
    g.text(38,157,"Lower bound on stationary trace distance for complete pair dephasing",navy,11,True)
    g.text(x(3),5,"Scaled signal strength (log scale)",navy,10.5,True,"center")
    xy=[]
    for step in range(601):
        t=step/100
        z=10**(t-3)
        b=z*z/(4*(1.5+2.5*z+z*z))
        xy.append((x(t),y(b)))
    g.curve(xy,teal,2.5)
    g.dot(x(3),y(.05),rust)
    g.text(x(3)-9,y(.05)+6,"0.05 at unit strength",rust,10,True,"right")
    g.finish()


if __name__=="__main__":
    draw()
