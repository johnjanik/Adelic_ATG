"""Vector figures for the control trace study. Requires ReportLab."""
import numpy as np
from pathlib import Path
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


def circuit():
    g=Chart("reset.pdf","Write, use and reverse the controller",166)
    g.text(3,151,"The list can control the pointer without leaving a permanent copy",navy,12,True)
    for y,label,right in [(111,'Data word A','Same word'),(71,'Ready register','Reset'),(31,'Ready pointer','Output')]:
        g.text(3,y-3,label,grey,10,True)
        g.segment(88,y,395,y,navy,1)
        g.text(403,y-3,right,navy,10,True)
    for x,label,top,bot,col in [(137,"Write",111,71,teal),(241,"Read",71,31,rust),(345,"Reverse",111,71,teal)]:
        g.segment(x,top,x,bot,col,1.8)
        g.dot(x,top,col)
        box(g,x,bot,60,22,label,col)
    g.text(241,88,"Ten orthogonal labels",rust,10,True,"center")
    g.text(238,4,"Only the register and the pointer participate in the middle operation.",grey,10,False,"center")
    g.finish()


def plot(name,title,curves,xticks,yticks,xlabel):
    g=Chart(name+'.pdf',title,223)
    X,Y=lambda x:42+x*413,lambda y:37+126*y
    g.text(2,208,title,navy,12,True)
    for x,txt in xticks:
        g.segment(X(x),Y(0),X(x),Y(1))
        g.text(X(x),22,txt,grey,9,False,"center")
    for y,txt in yticks:
        g.segment(X(0),Y(y),X(1),Y(y))
        g.text(34,Y(y)-3,txt,grey,9,False,'right')
    for j,(label,col,dots) in enumerate(curves):
        x=20+j*222
        g.segment(x,185,x+18,185,col,2.4)
        g.text(x+24,182,label,col,10,True)
        g.curve([(X(a),Y(b)) for a,b in dots],col)
        for a,b in dots:
            g.dot(X(a),Y(b),col)
    g.text(248,2,xlabel,navy,10,True,'center')
    g.finish()


def disturbance():
    x=np.linspace(0,1,11)
    plot('damage','Worst-case trace distance including a reference',
         [('Partner outcome discarded',rust,list(zip(x,.9-.6*x))),
          ('Conditioned on silence',teal,list(zip(x,.9-.9*x)))],
         [(a,f'{a:g}') for a in x[::2]],[(a,f'{a:g}') for a in x[::2]],
         'Overlap of residual records for distinct lists')


def gap():
    data=np.loadtxt('entropy.csv',delimiter=',',skiprows=1)
    plot('gap','Relative entropy in nats on logarithmic axes',
         [('Joint state',navy,[(log10(x/.01)/2,(log10(d)+7)/8) for x,d in data[:,:2]]),
          ('Information lost on restriction',rust,[(log10(x/.01)/2,(log10(d)+7)/8) for x,d in data[:,[0,3]]])],
         [(log10(a/.01)/2,f'{a:g}') for a in (.01,.02,.05,.1,.2,.5,1.)],
         [((i+7)/8,f'{10.**i:g}') for i in range(-7,2)],'Input coherence x')


if __name__=='__main__':
    install()
    circuit()
    gap()
    disturbance()
