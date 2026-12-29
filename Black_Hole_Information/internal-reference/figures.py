"""Vector figures for the internal phase reference study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from csv import DictReader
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



def route():
    g=Chart("routing.pdf","A fixed address and two endpoint labels",99)
    g.text(3,81,"Signal slot",navy,11,True)
    g.text(3,24,"Spare slot",navy,11,True)
    g.text(3,68,"fixed address z",grey,9)
    g.text(3,11,"fixed address w",grey,9)
    g.segment(86,74,476,74,grid,3)
    g.segment(86,19,476,19,grid,3)
    g.segment(86,74,212,74,teal,2.6)
    g.segment(86,19,212,19,rust,2.6)
    g.segment(212,19,271,74,rust,2.6)
    g.segment(212,74,271,19,teal,2.6)
    g.segment(271,19,353,19,teal,2.6)
    g.segment(271,74,353,74,rust,2.6)
    g.segment(353,74,412,19,rust,2.6)
    g.segment(353,19,412,74,teal,2.6)
    g.segment(412,74,476,74,teal,2.6)
    g.segment(412,19,476,19,rust,2.6)
    for x,t,col in ((171,"Contact 1",teal),(312,"Contact 2",rust)):
        g.dot(x,74,col)
        g.text(x,84,t,col,11,True,"center")
    g.text(239,4,"Swap labels",navy,10,False,"center")
    g.text(386,4,"Swap back",navy,10,False,"center")
    g.text(168,47,"Same sign",navy,10,True,"center")
    g.text(168,35,"at both contacts",navy,10,False,"center")
    g.text(115,84,"S",teal,10,True)
    g.text(115,4,"R",rust,10,True)
    g.text(441,84,"S",teal,10,True)
    g.text(441,4,"R",rust,10,True)
    g.finish()


def draw():
    install()
    route()
    g=Chart("probabilities.pdf","Availability and retained response",385)
    with open("availability.csv") as f:
        spare=list(DictReader(f))
    with open("ranks.csv") as f:
        ranks=list(DictReader(f))

    def axes(x,y,labels,levels):
        for v in levels:
            g.segment(43,y(v),463,y(v))
            g.text(36,y(v)-3,"%d%%"%round(100*v),grey,10,False,"right")
        for i in labels:
            g.text(x(i),y(levels[0])-15,f"{i:,}",grey,10,False,"center")

    g.text(2,369,"A    Probability of finding at least one reference",navy,12,True)
    x=lambda n:43+420*n/2500
    y=lambda v:229+100*v
    axes(x,y,[0,500,1000,1500,2000,2500],[0,.25,.5,.75,1])
    for col,key,offset,name in ((teal,"isolated_lower_estimate",5,"Exactly unchanged, lower bound"),
                                (rust,"first_order",245,"Unchanged to first order")):
        g.segment(offset,351,offset+18,351,col,2.3)
        g.text(offset+24,348,name,navy,10)
        g.curve([(x(int(a['extra_triples'])),y(float(a[key]))) for a in spare[:251]],col)
    g.dot(x(1000),y(float(spare[100]["isolated_lower_estimate"])),teal)
    g.text(x(1000)+7,y(.889)-13,"88.93% at 1,000 spares",teal,10,True)
    g.text(253,196,"Independent spare triples in one interval",grey,10,False,"center")
    g.text(2,168,"B    Fraction of the conditional slope retained",navy,12,True)
    x=lambda m:43+420*log2(m)/8
    y=lambda v:38+103*(v-.5)*2
    ticks=[1,2,4,8,16,32,64,128,256]
    axes(x,y,ticks,[.5,.6,.7,.8,.9,1.])
    g.segment(x(1),y(1.),x(256),y(1.),teal,2.6)
    g.text(50,127,"Shared sign",teal,10,True)
    values=[(x(int(a['labels'])),y(float(a['fraction']))) for a in ranks]
    g.curve(values,rust,1.6)
    for m in ticks:
        g.dot(*values[m-1],rust)
    g.text(250,72,"Shared continuous phase",rust,10,True)
    g.text(253,5,"Available tracial labels, doubling at each step",grey,10,False,"center")
    g.finish()


if __name__=="__main__":
    draw()
