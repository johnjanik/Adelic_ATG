"""Vector figures for the calibrated modular state study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from csv import DictReader
from math import sin, pi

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



def draw():
    install()
    g=Chart("readout.pdf","Two ways to test the local response",320)
    with open("digit.csv") as f:
        data=list(DictReader(f))
    with open("field.csv") as f:
        field=list(DictReader(f))
    def axes(x,y,levels,labels,ylabels):
        for a,label in zip(levels,ylabels):
            g.segment(48,y(a),458,y(a))
            g.text(40,y(a)-3,label,grey,10,False,"right")
        for i,label in labels:
            g.text(x(i),y(levels[0])-15,label,grey,10,False,"center")

    g.text(2,304,"A    Does the field remember the sign?",navy,12,True)
    x=lambda j:48+410*(j+8)/16
    y=lambda v:221+v*1460
    axes(x,y,[-.03,-.015,0,.015,.03],
         [(-8,"-1"),(-4,"-1/2"),(0,"0"),(4,"1/2"),(8,"1")],
         ["-0.030","-0.015","0","0.015","0.030"])
    g.segment(6,285,23,285,teal,2)
    g.text(28,282,"Original slope",navy)
    g.dot(132,285,blue)
    g.text(141,282,"Sign bit retained",navy)
    g.segment(255,285,273,285,rust,2)
    g.text(279,282,"Sign bit discarded",navy)
    amp=max(float(r["normal"]) for r in data)
    g.curve([(x(i/20),y(amp*sin(i*pi/160))) for i in range(-160,161)],teal)
    g.curve([(x(int(r["angle_in_pi_over_8"])),y(float(r["blind"]))) for r in data],rust)
    for r in data:
        g.dot(x(int(r["angle_in_pi_over_8"])),y(float(r["restored"])),blue)
    g.text(254,150,"Input phase in half turns",navy,10,True,"center")
    g.segment(0,139,480,139)
    g.text(2,120,"B    What fraction of entropy curvature reaches the three bins?",navy,12,True)
    x=lambda j:48+410*j/8
    y=lambda v:31+v*74
    axes(x,y,[0,.25,.5,.75,1],[(j,str(j)) for j in range(9)],
         ["0%","25%","50%","75%","100%"])
    g.curve([(x(0),y(0))]+[(x(float(r["amplitude"])),y(float(r["fraction_of_full"])))
                            for r in field],teal)
    for r in field[9::10]:
        g.dot(x(float(r["amplitude"])),y(float(r["fraction_of_full"])),teal)
    g.text(454,84,"97.06% at eight units",navy,10,True,"right")
    g.text(254,2,"Incoming displacement",navy,10,True,"center")
    g.finish()


if __name__=="__main__":
    draw()
