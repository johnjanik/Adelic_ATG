"""Vector figures for the arithmetic routing study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from csv import DictReader
from math import pi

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
    g=Chart('energy.pdf','Energy used and fraction of signal recovered',372)
    with open('ledger.csv') as f:
        ledger=list(DictReader(f))
    with open('supply.csv') as f:
        supply=list(DictReader(f))

    def axes(x,y,labels,levels,percent=False):
        for v in levels:
            g.segment(51,y(v),466,y(v))
            name=f"{v:.0%}" if percent else f"{v:.2f}"
            g.text(43,y(v)-3,name,grey,10,False,"right")
        for i in labels:
            name=f"{i:g}" if percent else f"{i:.0%}"
            g.text(x(i),y(levels[0])-14,name,grey,10,False,"center")

    g.text(2,355,"A    Cost on the unperturbed signal and a tracial reference",navy,12,True)
    x=lambda v:51+415*v
    y=lambda w:222+94*w/.12
    axes(x,y,[0,.25,.5,.75,1],[0,.03,.06,.09,.12])
    g.curve([(x(float(a['visibility'])),y(float(a['baseline_cost']))) for a in ledger],teal)
    g.text(51,330,"Minimum change in modular energy",teal,10,True)
    g.dot(x(1),y(float(ledger[-1]['baseline_cost'])),teal)
    g.text(457,303,"Full transfer   0.115525",teal,10,True,"right")
    g.text(259,190,"Fraction of the original slope",grey,10,False,"center")

    g.text(2,164,"B    Visibility supplied by many identically pulsed records",navy,12,True)
    x=lambda a:51+415*a/5
    y=lambda v:36+97*v
    axes(x,y,range(6),[0,.25,.5,.75,1],True)
    for key,c,offset,name in [('paired',teal,51,'Paired contact'),('sequential',rust,183,'Sequential route'),
                              ('collective_lower',blue,315,'Collective lower bound')]:
        g.segment(offset,148,offset+14,148,c,2.1)
        g.text(offset+20,145,name,navy,9.7,True)
        g.curve([(x(float(a['alpha'])),y(float(a[key]))) for a in supply
                 if key!='collective_lower' or float(a['alpha'])>=pi/2],c,1.9,key=='collective_lower')
    g.text(259,4,"Scaled supply amplitude",grey,10,False,"center")
    g.finish()

    g=Chart('clock.pdf','The four-state path register',90)
    for j in range(3):
        x=31+139*j
        g.segment(x+10,43,x+129,43,grey,1.5)
        for y in [39,47]:
            g.segment(x+19,y,x+10,43,grey,1.2)
            g.segment(x+120,y,x+129,43,grey,1.2)
        g.text(x+69,60,["First contact","Exchange","Second contact"][j],
               [teal,rust,teal][j],11,True,"center")
        g.text(x+69,24,["Encode and turn","Swap neutral labels","Turn and decode"][j],
               navy,9.5,False,"center")
    for j in range(4):
        x=31+139*j
        g.c.setFillColor(HexColor(navy))
        g.c.circle(x,43,10,fill=1,stroke=0)
        g.text(x,39.5,str(j),"#FFFFFF",10,True,"center")
    g.text(240,3,"Both endpoint paths visit the same signal position twice.",grey,10,False,"center")
    g.finish()


if __name__=="__main__":
    draw()
