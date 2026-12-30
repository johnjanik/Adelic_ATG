"""Vector figures for the phase return study. Requires ReportLab."""
import math
from pathlib import Path
import csv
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


def arcs():
    c=Chart('sectors.pdf','One frequency, three admission rules',164)
    for j,(start,stop,name,col,out) in enumerate([
        (90,180,'Negative and falling',teal,'quarter-turn'),
        (90,270,'Negative',blue,'half-turn'),
        (135,180,'Narrower sector',rust,'eighth-turn')]):
        x=80+j*160
        y=88
        c.text(x,150,name,navy,11,True,'center')
        c.c.setFillColor(HexColor(col))
        c.c.setStrokeColor(HexColor(grid))
        c.c.setLineWidth(.8)
        c.c.wedge(x-45,y-45,x+45,y+45,start,stop-start,fill=1,stroke=0)
        c.c.circle(x,y,45,stroke=1,fill=0)
        c.segment(x-52,y,x+52,y,grey,.55)
        c.segment(x,y-50,x,y+50,grey,.55)
        c.dot(x+45,y,navy)
        c.text(x+55,y-3,'X',grey,9,True)
        c.text(x+4,y+45,'Y',grey,9,True)
        c.text(x,20,out,col,11,True,'center')
    c.text(240,3,'Start at the dot. The signal rotates counterclockwise.',grey,9.5,False,'center')
    c.finish()


def predicted():
    c=Chart('probe.pdf','Change the flag gap with the same timing records',198)
    c.text(4,182,'Decoded phase in turns at a fixed readout time',navy,13,True)
    x=lambda v:44+v*305
    y=lambda v:39+v*124
    for j in range(5):
        c.segment(x(0),y(j/4),x(1),y(j/4))
        c.segment(x(j/4),y(0),x(j/4),y(1))
        c.text(35,y(j/4)-3,['0','1/8','1/4','3/8','1/2'][j],grey,10,False,'right')
        c.text(x(j/4),22,f'{j/4:g}',grey,10,False,'center')
    for slope,col,name in [(1,blue,'Negative'),(.5,teal,'Negative and falling'),
                           (.25,rust,'Narrower sector'),(0,grey,'Compensation')]:
        c.curve([(x(0),y(0)),(x(1),y(slope))],col)
        c.dot(x(1),y(slope),col)
        c.text(x(1)+9,y(slope)-3,name,col,10.3,True)
    c.text(198,4,'Flag gap divided by the beat frequency',navy,10,True,'center')
    c.finish()


def linear():
    c=Chart('linear.pdf','First return under a direct linear exchange',185)
    c.text(4,169,'Peak transfer probability before the first return',navy,13,True)
    x=lambda v:42+v*408
    y=lambda v:38+v*106
    for j in range(5):
        c.segment(x(0),y(j/4),x(1),y(j/4))
        c.segment(x(j/4),y(0),x(j/4),y(1))
        c.text(33,y(j/4)-3,f'{j/4:g}',grey,10,False,'right')
        c.text(x(j/4),21,['0','1/4','1/2','3/4','1'][j],grey,10,False,'center')
    c.curve([(x(j/100),y(4*(j/100)*(1-j/100))) for j in range(101)],teal)
    c.dot(x(.25),y(.75),rust)
    c.text(x(.25)-9,y(.75)+10,'75% at a quarter-turn',rust,10,True,'right')
    c.dot(x(.5),y(1),teal)
    c.text(x(.5)+12,y(1)+5,'Full transfer',teal,10,True)
    c.text(246,4,'Bright phase at return, in turns',navy,10,True,'center')
    c.finish()


def finite():
    c=Chart('finite.pdf','Two finite interference measurements',197)
    c.text(4,180,'A correct population can hide a loss of interference',navy,13,True)
    x=lambda j:47+52*j
    y=lambda a:42+100*a
    with open('spin.csv') as f:
        data=list(csv.DictReader(f))
    peak=[a for a in data if float(a['angle_over_pi'])==.75]
    end=[a for a in data if float(a['angle_over_pi'])==2]
    for j in range(6):
        c.segment(x(0),y(j/5),x(6),y(j/5))
        c.text(38,y(j/5)-3,f'{j/5:g}',grey,10,False,'right')
    for j,row in enumerate(end):
        c.text(x(j),24,row['copies_per_axis'],grey,10,False,'center')
    for col,values,k,yy,label in [(teal,peak,'upper',151,'Loaded probability'),
                                   (rust,end,'decoded_imag',121,'Decoded sine')]:
        pts=[(x(i),y(float(a[k]))) for i,a in enumerate(values)]
        c.curve(pts,col,2)
        for a,b in pts:
            c.dot(a,b,col)
        c.segment(*pts[-1],370,yy,col,.85)
        c.text(375,yy-3,label,col,10.3,True)
    c.text(200,4,'Pure timing records per component',navy,10,True,'center')
    c.finish()


if __name__=='__main__':
    install()
    arcs()
    predicted()
    linear()
    finite()
