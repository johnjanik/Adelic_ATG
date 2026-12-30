"""Vector figures for the modular half-turn study. Requires ReportLab."""
import numpy as np
from pathlib import Path
from math import cos, sin, pi, sqrt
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



def plot(title, file, labels, functions, axes):
    g = Chart(file,title,234)
    g.text(2,216,title,navy,12,True)
    X, Y = lambda a: 35+425*a, lambda b: 38+135*b
    for i in range(6):
        left = X(i/5)
        g.segment(left,38,left,173)
        g.text(left,22,f'{i/5:g}',grey,9,False,'center')
    for i in range(5):
        low = Y(i/4)
        g.segment(35,low,460,low)
        g.text(28,low-3,f'{i/4:g}',grey,9,False,'right')
    g.text(244,3,axes,navy,10,True,'center')
    for n,(f, label, col) in enumerate(zip(functions, labels, (teal,rust))):
        ll = 26+n*220
        g.segment(ll,194,ll+18,194,col,2)
        g.text(ll+24,191,label,col,10,True)
        g.curve([(X(x),Y(f(x))) for x in np.linspace(0,1,400)],col)
        for a in (0,1):
            g.dot(X(a),Y(f(a)),col)
    g.finish()


def masks():
    g = Chart('masks.pdf','The two words that can remain coherent',171)
    g.text(2,156,'Which data words share a four-position clock?',navy,12,True)
    g.text(68,129,'Data bits',grey,10,True,'center')
    g.text(240,129,'Pointer positions',grey,10,True,'center')
    g.text(418,129,'Partner list',grey,10,True,'center')
    for i in range(6):
        g.text(179+25*i,111,str(i),grey,9,False,'center')
    for i,(a,y,leg) in enumerate([('100011',90,'A'),('011100',56,'Complement'),('100101',16,'B')]):
        col = teal if i < 2 else rust
        g.text(2,y-3,leg,col,10,True)
        g.text(101,y-4,a,navy,12,True,'center')
        g.segment(143,y,159,y,col,1)
        S = [j for j in range(1,6) if a[j]!=a[0]]
        for k in range(6):
            x = 179+25*k
            selected = k in [0]+S
            g.c.setFillColor(HexColor((navy if k==0 else col) if selected else '#EDF1F4'))
            g.c.roundRect(x-9,y-9,18,18,3,fill=1,stroke=0)
            if k==0:
                g.text(x,y-3,'R','#FFFFFF',9,True,'center')
            if k in S:
                g.text(x,y-3,str(k),'#FFFFFF',9,True,'center')
        g.text(418,y-4,'{ '+', '.join(map(str,S))+' }',col,11,True,'center')
    g.segment(1,36,476,36)
    g.finish()


if __name__ == '__main__':
    from probes import bound
    install()
    masks()
    plot('A reversible operation on all eight starts','assembly.pdf',
         ('Return probability','Failure of unitarity in operator norm'),
         (lambda z:(5+3*cos(pi*z))/8, lambda z:sqrt(3)/2*sin(pi*z)),
         'Fraction of the modular half-turn')
    plot('Minimum errors forced by the full clock','floors.pdf',
         ('Exact minimum for the even probe','Two-probe bound with free phases'),
         (lambda x:bound(x)[0],lambda x:bound(x)[1]),'Input coherence x')
