"""Vector figures for the auxiliary sign correlation study. Requires ReportLab."""
import numpy as np
from pathlib import Path
import csv
from math import log10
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



def box(g,x,y,w,h,title,col):
    g.c.setFillColor(HexColor(col))
    g.c.roundRect(x-w/2,y-h/2,w,h,5,fill=1,stroke=0)
    g.text(x,y-3.4,title,"#FFFFFF",10,True,"center")


def experiment():
    g=Chart('experiment.pdf','Three preparations, same intervening motion',170)
    g.text(1,156,'Three tests of one fixed relative modular motion',navy,12,True)
    for i,(name,steps,final) in enumerate([
            ('Initial label',['Write','Evolve','Read X'],'Multiply by the input sign'),
            ('Repeat test',['Write','Read X','Evolve','Read X'],'Compare the two readings'),
            ('Omit write',['Evolve','Read X'],'Average the result')]):
        y=124-43*i
        g.text(1,y-3,name,navy,10,True)
        g.segment(80,y,340,y,grey,1)
        for j,t in enumerate(steps):
            box(g,111+65*j,y-11,56,22,t,{'Write':navy,'Evolve':teal,'Read X':rust}[t])
        g.text(352,y-3,final,grey,9.4)
    g.text(1,3,'The readouts are made on calibration copies. A live quantum input can still be reversed.',grey,9.5)
    g.finish()


def pivot():
    data=np.loadtxt('pivot.csv',delimiter=',',skiprows=1)
    g=Chart('pivot.pdf','Relative entropy for a phase change at the pivot',220)
    X=lambda x:54+410*log10(100*x)/2
    Y=lambda y:35+124*(12+log10(y))/13
    g.text(1,204,'Distinguishability of a pivot phase change, in nats',navy,12,True)
    for v in (.01,.02,.05,.1,.2,.5,1):
        g.segment(X(v),35,X(v),159)
        g.text(X(v),20,f'{v:g}',grey,9,False,'center')
    for v in (-12,-9,-6,-3,0):
        g.segment(54,Y(10**v),464,Y(10**v))
        g.text(46,Y(10**v)-3,f'{10.**v:g}',grey,9,False,'right')
    for j,(label,col,y) in enumerate([('Original state',navy,1),('Maximum in a successful processor',rust,4)]):
        x=38+j*180
        g.segment(x,180,x+20,180,col,2.3)
        g.text(x+26,177,label,col,10,True)
        pts=[(X(q[0]),Y(q[y])) for q in data]
        g.curve(pts,col)
        for a,b in pts:
            g.dot(a,b,col)
    g.text(250,3,'Pulse coherence x, both axes logarithmic',navy,10,True,'center')
    g.finish()


def rate():
    with open('leading.csv',encoding='utf8') as f:
        data=[row for row in csv.DictReader(f)]
    g=Chart("rates.pdf","Classifying sign losses by exchange distance",153)
    g.text(1,138,'Earliest exchange that changes the partner list',navy,12,True)
    g.text(1,116,'Phase write',grey,10,True)
    g.text(164,116,'No change',grey,10,True,'center')
    g.text(284,116,'One exchange',grey,10,True,'center')
    g.text(411,116,'Two exchanges',grey,10,True,'center')
    for j,r in enumerate([4,5]):
        y=91-33*j
        counts=[sum(int(q['bits'])==r and int(q['distance'])==d for q in data) for d in range(3)]
        g.text(1,y-3,['Four comparisons','Five single sites'][j],navy,10,True)
        for d,num in enumerate(counts):
            box(g,[164,284,411][d],y-12,106,24,str(num),[teal,rust,blue][d] if num else grey)
    for d,desc in enumerate(['Zero','Fourth order','Sixth order']):
        g.text([164,284,411][d],24,desc,[teal,rust,blue][d],10,True,'center')
    g.text(1,24,'Initial curvature',navy,10,True)
    g.text(1,4,'Orders are in x for the fractional loss of correlation at the beginning of the motion.',grey,9.5)
    g.finish()


if __name__=='__main__':
    install()
    experiment()
    pivot()
    rate()
