"""Vector figures for the autonomous clock study. Requires ReportLab."""
import csv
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


def pathways():
    g=Chart('paths.pdf','From two densities to a four-port clock',156)
    g.text(1,142,'What can drive the same detector?',navy,13,True)
    g.text(1,115,'Full comparison',grey,10,True)
    g.text(1,79,'Recovered clock',grey,10,True)
    g.text(1,43,'Native encoding',grey,10,True)
    for y in (118,82,46):
        for x in (216,339):
            g.segment(x-10,y,x+9,y,grey)
            g.curve([(x+5,y-3),(x+9,y),(x+5,y+3)],grey,1)
    for y,parts in [(118,('Two states','Relative cocycle','May fail to compose')),
                    (82,('Order boundary','Rank-one lines','One modular group')),
                    (46,('Rational gap','Coherent ports','Arithmetic group'))]:
        for i,(x,w) in enumerate([(154,103),(277,101),(415,130)]):
            col=navy if i==0 else rust if i==2 and y==118 else teal
            box(g,x,y,w,24,parts[i],col)
    g.text(1,6,'The recovered group equals the full comparison exactly when the upper order bound holds.',grey,10)
    g.finish()


def graph(file,title,lines,xs,ys,xtitle,logx=False,logy=False):
    g=Chart(file+'.pdf',title,226)
    g.text(1,211,title,navy,12,True)
    def scale(v,limits,a,b,lg):
        f=log10 if lg else float
        return a+(b-a)*(f(v)-f(limits[0]))/(f(limits[-1])-f(limits[0]))
    X=lambda x:scale(x,xs,52,459,logx)
    Y=lambda y:scale(y,ys,39,163,logy)
    for x in xs:
        g.segment(X(x),39,X(x),163)
        g.text(X(x),24,f'{x:g}',grey,9,align='center')
    for y in ys:
        g.segment(52,Y(y),459,Y(y))
        g.text(44,Y(y)-3,f'{y:g}',grey,9,align='right')
    g.text(253,3,xtitle,navy,10,True,'center')
    for i,(label,points,col) in enumerate(lines):
        x=[20,183,344][i] if len(lines)==3 else [40,258][i]
        g.segment(x,187,x+18,187,col,2.5)
        g.text(x+24,184,label,navy,10,True)
        xy=[(X(a),Y(b)) for a,b in points]
        assert all(51<x<460 and 38<y<164 for x,y in xy)
        g.curve(xy,col,2)
        for x,y in xy:g.dot(x,y,col)
    g.finish()


def curves():
    with open('examples.csv') as f: vals=list(csv.DictReader(f))
    curves=[]
    for j,label,col in [('32','Full auxiliary access',rust),('1','First pair open',navy),('7','Three-bit shift',teal)]:
        pts=[(float(m['x']),float(m['price_bits'])) for m in vals if m['generator']==j]
        curves.append((label,pts,col))
    graph('order','Excess upper ratio in bits per copy',curves,
          [0,.1,.2,.3,.4,.5,.6,.7,.8,.9],[0,.1,.2,.3,.4,.5,.6],'Pulse coherence x')
    with open('ladder.csv') as f: vals=list(csv.DictReader(f))
    lines=[]
    for j,label,col in [('upper_bound','Uniform upper bound',navy),('choi_loss','Quarter-turn infidelity',rust)]:
        pts=[(int(m['length']),float(m[j])) for m in vals if int(m['length'])>=8]
        lines.append((label,pts,col))
    graph('scales','Autonomous approximation on the 80-dimensional corner',lines,
          [8,16,32,64,128,256,512,1024,2048],[1.e-8,1.e-6,1.e-4,1.e-2,1.],
          'Length of each time register, both axes logarithmic',True,True)


if __name__=='__main__':
    install()
    pathways()
    curves()
