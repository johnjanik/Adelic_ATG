"""Vector figures for the local arithmetic flip study. Requires ReportLab."""
import numpy as np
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



def box(g,x,y,w,h,title,col):
    g.c.setFillColor(HexColor(col))
    g.c.roundRect(x-w/2,y-h/2,w,h,5,fill=1,stroke=0)
    g.text(x,y-3.4,title,"#FFFFFF",10,True,"center")


def branches():
    g=Chart('branches.pdf','The two branches of the reversible contact',145)
    g.text(1,126,'Where does the relative phase live?',navy,13,True)
    for j,t in enumerate(['Before loading','During the wait','After reversal']):
        x=[121,263,409][j]
        g.text(x,100,t,grey,10,True,'center')
    for i,(name,col,mid,out) in enumerate([('Bright',rust,'Upper level','Lower, phase gain'),
                                           ('Dark',teal,'Lower level','Lower, phase 0')]):
        y=75-32*i
        g.text(0,y-3,name,col,11,True)
        for a,b in [(179,204),(321,340)]:
            g.segment(a,y,b,y,col,1)
            g.curve([(b-4,y+3),(b,y),(b-4,y-3)],col,1)
        box(g,121,y,110,22,'Lower level',navy)
        box(g,263,y,110,22,mid,col)
        box(g,409,y,132,22,out,col)
    g.text(240,8,'During the wait, a joint measurement of pointer and level reads the phase.',navy,10,True,'center')
    g.finish()


def paths():
    g=Chart('paths.pdf','Two allowed arithmetic orbits',155)
    g.text(1,137,'The same generator on two different sources',navy,13,True)
    for i,(x,col,cap,lab) in enumerate([(106,teal,'Isolated pair','Exact transfer'),(344,rust,'Three levels','At most 1/2 in the middle')]):
        g.text(x,111,cap,col,11,True,'center')
        xs=[x-56,x+56] if not i else [x-90,x,x+90]
        g.segment(xs[0],65,xs[-1],65,col,1.5)
        if i:
            g.curve([(x-90+180*s,65+110*s*(1-s)) for s in np.linspace(0,1,80)],grey,1.3,True)
        for u,t in zip(xs,['1','21/20','441/400']):
            g.dot(u,65,col)
            g.text(u,45,t,navy,10,True,'center')
        g.text(x,13,lab,navy,11,True,'center')
    g.segment(212,9,212,117)
    g.finish()


def trade():
    g=Chart('trade.pdf','Visibility and quarter-turn error',184)
    g.text(0,168,'How much phase remains visible on the pointer alone?',navy,13,True)
    x=lambda v:40+410*v
    y=lambda v:40+104*v
    for i in range(5):
        a=i/4
        g.segment(x(a),40,x(a),144)
        g.text(x(a),24,f'{a:g}',grey,10,False,'center')
    for t in [0,.5,1]:
        g.segment(x(0),y(t),x(1),y(t))
        g.text(30,y(t)-3,f'{t:g}',grey,10,False,'right')
    g.curve([(x((1-np.cos(t))/2),y(np.sin(t))) for t in np.linspace(0,np.pi,300)],teal,2)
    g.text(245,5,'Error after reversal at a quarter-turn',navy,10,True,'center')
    for a,label in [(0,'Exact clock'),(.1,'Visibility 0.6'),(.5,'Full visibility')]:
        b=2*np.sqrt(a*(1-a))
        g.dot(x(a),y(b),rust)
        g.text(x(a)+9,y(b)+5 if a==0 else y(b)-18,label,rust,10,True)
    g.finish()


def prime():
    g=Chart('prime.pdf','Uniform error from records unable to move at seven',184)
    g.text(0,168,'A lower bound on worst-time error',navy,13,True)
    x=lambda v:38+416*v/128
    y=lambda v:42+158*v
    for i in [0,16,32,64,96,128]:
        g.segment(x(i),42,x(i),138)
        g.text(x(i),27,str(i),grey,10,False,'center')
    for v in [0,.2,.4,.6]:
        g.segment(x(0),y(v),x(128),y(v))
        g.text(26,y(v)-3,f'{v:g}',grey,10,False,'right')
    g.curve([(x(i),y(.95664473377**12*.95945180466**i)) for i in range(129)],rust,2)
    with open('inert.csv') as f:
        for r in csv.DictReader(f):
            k=int(r['fresh'])
            if k in [1,16,32,64,100,128]:
                g.dot(x(k),y(float(r['recurrence_floor'])),rust)
    g.text(230,110,'All twelve original triples included',navy,10,True)
    g.text(230,94,'Exact reversal at time zero',grey,10)
    g.text(244,5,'Additional unrestricted triples',navy,10,True,'center')
    g.finish()


if __name__=='__main__':
    install()
    branches()
    paths()
    trade()
    prime()
