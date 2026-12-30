"""Vector figures for the arithmetic inclusion study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from csv import DictReader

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
    g=Chart("timing.pdf","Ordered timing observations and surviving coherences",143)
    for center,title,kept,desc,col in (
            (82,"Separate clocks",(), "4 matrix units",grey),
            (240,"Synchronized clocks",((1,2),(2,1)), "6 matrix units",teal),
            (398,"Neutral total clock","all", "16 matrix units",rust)):
        g.text(center,130,title,col,11,True,"center")
        for k in range(4):
            g.text(center-27+18*k,111,f"{k:02b}",grey,8.7,False,"center")
            g.text(center-48,93-18*k,f"{k:02b}",grey,8.7,False,"center")
        for i in range(4):
            for j in range(4):
                face=navy if i==j else col if kept=="all" or (i,j) in kept else "#E6EEF1"
                g.c.setFillColor(HexColor(face))
                g.c.rect(center-35+18*j,88-18*i,16,16,fill=1,stroke=0)
        g.text(center,11,desc,col,10,True,"center")
    g.finish()

    with open("synchrony.csv", newline="", encoding="utf-8") as data:
        samples = [{k:float(v) for k,v in r.items()} for r in DictReader(data)]
    g = Chart("frequencies.pdf", "Middle coherence under two choices of first-arm clocks", 181)
    x = lambda t: 33+6.98*t
    y = lambda q: 58+90*q
    for tick in (0, 0.5, 1):
        g.segment(x(0), y(tick), x(60), y(tick), grid)
        g.text(23,y(tick)-3,f"{tick:g}",align="right")
    for tick in range(0,61,10):
        g.segment(x(tick),31,x(tick),y(1),grid)
        g.text(x(tick),19,str(tick),align="center")
    g.text(34,167,"Retained middle amplitude",navy,11,True)
    g.text(x(30),3,"Half-width of modular averaging interval",grey,10,False,"center")
    for key,col in (("equal_frequencies",teal),("mixed_frequencies",rust)):
        g.curve([(x(r["time"]),y(r[key])) for r in samples],col,2)
    g.text(x(59),154,"Identical first arms",teal,10,True,"right")
    g.text(x(24),y(0.54),"Frequencies differing by log(9/8)",rust,10,True)
    g.finish()


if __name__=="__main__":
    draw()
