"""Vector figures for the modular response note. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log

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


def draw(data,oscillation,areas):
    install()
    chart=Chart("tail.pdf","Response between numerator and denominator cells")
    x=lambda s:36+278*(log(s,2)+3)/13
    y=lambda s:32+120*s
    for level in [0,.25,.5,.75,1.]:
        chart.segment(36,y(level),314,y(level))
        chart.text(28,y(level)-3,f"{level:g}",size=9,align="right")
    for R in [.125,.5,2,8,32,128,512]:
        chart.text(x(R),18,f"{R:g}",size=9,align="center")
    chart.text(38,159,"Distance times the static response",size=9.5)
    chart.text(170,3,"Separation R on a logarithmic scale",size=10,bold=True,align="center")
    for col,color in [(3,grey),(1,teal),(4,rust)]:
        chart.curve([(x(row[0]),y(row[col])) for row in data],color,w=1.5 if col==3 else 2.5,dashed=(col==3))
    chart.key(145,grey,"Uniform profiles","Reference for both primes")
    chart.key(99,teal,"Prime 2","Faster approach to one")
    chart.key(53,rust,"Prime 13","Smaller jump rate")
    chart.finish()

    chart=Chart("dyadic.pdf","A dyadic calibration leaves a periodic signal")
    x=lambda s:36+278*s
    y=lambda s:89+5.45*s
    for level in [-10,-5,0,5,10]:
        chart.segment(36,y(level),314,y(level),grey if level==0 else grid)
        chart.text(28,y(level)-3,str(level),size=9,align="right")
    for t in [0,.25,.5,.75,1.]:
        chart.text(x(t),15,f"{t:g}",size=9,align="center")
    chart.text(37,155,"Deviation from the mean in parts per million",size=9.5)
    chart.text(176,1,"Fractional part of log base 2 of R",size=10,bold=True,align="center")
    chart.curve([(x(row[0]),y(1.e6*(row[2]*log(2)/.375-1.))) for row in oscillation],blue,2.6)
    chart.key(137,blue,"Rounded height","One doubling of R")
    chart.key(92,grey,"Mean coefficient","0.54101064")
    chart.key(47,rust,"Peak deviation","About 9.88 parts per million")
    chart.finish()

    chart=Chart("area.pdf","Where does the transverse area change?")
    values=[row for row in areas if row[2]==10000 and (row[0],row[1]) in [(0,1),(1,1),(2,2)]]
    x=lambda s:121+190*s/.04
    for i in range(5):
        chart.segment(x(i/100),23,x(i/100),148)
        chart.text(x(i/100),10,str(i),size=9,align="center")
    chart.text(122,156,"Area deficit as a percent of the total vacuum area",size=9)
    chart.key(137,teal,"On the pulse","Even numerator")
    chart.key(87,rust,"Outside the pulse","Complementary residues")
    chart.key(37,grey,"All three tests","Same vacuum force")
    for i,row in enumerate(values):
        yy=130-i*44
        chart.text(3,yy-5,["Radial change","Local, strength 1","Local, strength 2"][i],navy,size=10,bold=True)
        for v,col,delta in [(1/3-row[5],teal,2),(2/3-row[6],rust,-12)]:
            chart.c.setFillColor(HexColor(col))
            chart.c.rect(121,yy+delta,max(x(v)-121,0),10,fill=1,stroke=0)
    chart.finish()
