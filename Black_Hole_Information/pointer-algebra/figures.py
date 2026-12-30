"""Vector figures for the pointer algebra study. Requires ReportLab."""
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


def choices():
    g=Chart("choices.pdf","Three different inclusions",167)
    g.text(2,152,"Which modular action is being restricted?",navy,12,True)
    g.text(2,131,"Algebra used during storage",grey,10,True)
    g.text(231,131,"Consequence for the motion",grey,10,True)
    for j,(left,right,sub,col) in enumerate([
      ("Full joint state","Two blocks of size 40","The clock mixes partner lists.",rust),
      ("Persistent auxiliary algebra","Four ports per partner list","Clean reversal fixes the motion.",teal),
      ("Transported records only","Several possible clocks","Reversal can succeed even if the words mix.",blue)]):
        y=104-40*j
        g.segment(176,y,219,y,grey,1.1)
        g.curve([(212,y+4),(219,y),(212,y-4)],grey,1.1)
        box(g,89,y-13,174,26,left,col)
        g.text(231,y+1,right,navy,10,True)
        g.text(231,y-12,sub,grey,9.4)
    g.finish()


def scales():
    data=np.loadtxt('scales.csv',delimiter=',',skiprows=1)
    g=Chart('scaling.pdf','Weak pulse comparison',224)
    X=lambda x:55+(4+log10(x))*404/3.68
    Y=lambda y:35+(5+log10(y))*132/5
    g.text(2,209,'Error on ready inputs at the half-turn',navy,12,True)
    for v in (.0001,.001,.01,.1,.4):
        g.segment(X(v),35,X(v),167)
        g.text(X(v),21,f'{v:g}',grey,9,False,'center')
    for v in (.00001,.0001,.001,.01,.1,1):
        g.segment(55,Y(v),459,Y(v))
        g.text(48,Y(v)-3,('0.00001' if v<.0001 else f'{v:g}'),grey,9,False,'right')
    for j,(label,color) in enumerate([('One exchange',rust),('Two exchanges',teal)]):
        x=36+j*213
        g.segment(x,186,x+23,186,color,2.3)
        g.text(x+30,183,label,color,10,True)
        line=[(X(d[0]),Y(d[2+j])) for d in data]
        g.curve(line,color)
        for a,b in line:
            g.dot(a,b,color)
    g.text(256,3,'Pulse coherence x, both axes logarithmic',navy,10,True,'center')
    g.finish()


def record():
    with open('probe.csv',encoding='utf8') as f:
        rows=[a for a in csv.DictReader(f) if a['bits']=='4']
    g=Chart('signals.pdf','Correlation is sensitive to word changes',152)
    g.text(2,137,'A local measurement with and without the initial sign',navy,12,True)
    g.text(2,116,'Four auxiliary pairs, x = 0.2',grey,10)
    base=116
    for i,(j,name) in enumerate([(0,'Separate labels'),(1,'One active bit'),(-1,'Full algebra')]):
        y=88-26*i
        v=float(rows[j]['correlation'])
        g.text(2,y-3,name,navy,10,True)
        g.segment(base,y,base+300,y,grid,9)
        g.segment(base,y,base+1500*v,y,teal if j==0 else rust,9)
        g.text(base+309,y-3,f'{v:.5f}',navy,10,True)
    g.text(2,8,'All three give the same auxiliary distribution when the initial word is ignored.',grey,10)
    g.finish()


if __name__=='__main__':
    install()
    choices()
    scales()
    record()
