"""Vector figures for the autonomous cycle study. Requires ReportLab."""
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


def timeline():
    g=Chart('timeline.pdf','A reversible quarter-turn and a full recurrence',141)
    g.text(1,124,'A readable output and a return to the beginning are different events',navy,12,True)
    g.segment(28,76,450,76,grid,2)
    for i,label in enumerate(['Input','Prepare','Load','Wait','Wait','Unload','Read','Rewind','Input']):
        x=28+52.5*i
        col=rust if i in [2,3,4] else teal if i in [1,5,6] else navy
        g.text(x,94,label,col,10,True,'center')
        g.dot(x,76,col)
        g.text(x,58,str(i),grey,10,True,'center')
    g.curve([(133,49),(133,40),(238,40),(238,49)],rust,1)
    g.text(185,23,'One quarter-turn',rust,10,True,'center')
    g.segment(343,49,343,33,teal,1)
    g.text(343,18,'Flag restored',teal,10,True,'center')
    g.finish()


def legend(g,names,y):
    for x,t,c in names:
        g.segment(x,y,x+14,y,c,2.25)
        g.text(x+19,y-3,t,navy,10,True)


def between():
    g=Chart('between.pdf','Different logarithms between identical readings',206)
    g.text(1,190,'Probability of finding the bright flag on the wrong level',navy,13,True)
    legend(g,[(35,'Consecutive frequencies',teal),(253,'One frequency shifted by eight',rust)],166)
    x=lambda t:40+(t-2)*207
    y=lambda a:38+a*625
    for t in [2.,2.5,3.,3.5,4.]:
        g.segment(x(t),38,x(t),138)
        g.text(x(t),22,f'{t:g}',grey,10,False,'center')
    for v in [0,.05,.1,.15]:
        g.segment(x(2),y(v),x(4),y(v))
        g.text(29,y(v)-3,f'{v:g}',grey,10,False,'right')
    with open('between.csv') as f:
        rows=[list(map(float,row)) for row in list(csv.reader(f))[1:] if 2<=float(row[0])<=4]
    for k,col in [(2,rust),(1,teal)]:
        g.curve([(x(a[0]),y(a[k])) for a in rows],col,2)
    for t in [2,3,4]:g.dot(x(t),y(0),navy)
    g.text(245,3,'Clock reading',navy,10,True,'center')
    g.finish()


def sweep():
    g=Chart('sweep.pdf','Stage probabilities for a local autonomous controller',201)
    g.text(1,185,'A travelling controller with 128 links',navy,13,True)
    names=['Entry','Prepared','Loaded','Unloaded','Restored']
    cols=[grey,blue,teal,rust,navy]
    legend(g,[(x,t,c) for x,t,c in zip([22,100,190,273,373],names,cols)],161)
    x=lambda t:37+t*417
    y=lambda a:41+a*94
    for t in np.linspace(0,1,9):
        g.segment(x(t),41,x(t),135)
        if t in [0,.25,.5,.75,1]:
            g.text(x(t),25,f'{t:g}',grey,10,False,'center')
    for v in [0,.5,1]:
        g.segment(x(0),y(v),x(1),y(v))
        g.text(27,y(v)-3,f'{v:g}',grey,10,False,'right')
    with open('profile.csv') as f:
        rows=[list(map(float,row)) for row in list(csv.reader(f))[1:]]
    for k,col in enumerate(cols,1):
        g.curve([(x(a[0]),y(a[k])) for a in rows],col,2)
    g.text(245,4,'Fraction of the forward sweep',navy,10,True,'center')
    g.finish()


def convergence():
    g=Chart('errors.pdf','Autonomous sweep errors at two times',196)
    g.text(1,180,'Vector errors in the local model',navy,13,True)
    legend(g,[(38,'Equal gaps, end',blue),(175,'Idle memory, end',teal),(321,'Midpoint probes',rust)],155)
    x=lambda n:48+66*(np.log2(n)-4)
    y=lambda a:40+39*(np.log10(a)+2.7)
    with open('sweep.csv') as f:
        rows=[list(map(float,row)) for row in list(csv.reader(f))[1:]]
    for n,*_ in rows:
        g.segment(x(n),39,x(n),135)
        g.text(x(n),24,str(round(n)),grey,10,False,'center')
    for v in [.002,.005,.01,.05,.1,.5]:
        g.segment(x(16),y(v),x(1024),y(v))
        g.text(35,y(v)-3,f'{v:g}',grey,10,False,'right')
    with open('matched.csv') as f:
        same=[list(map(float,row)) for row in list(csv.reader(f))[1:]]
    for a,b in zip(rows,same):
        assert a[0]==b[0]
        a.append(b[1])
    for k,col in [(2,rust),(1,teal),(-1,blue)]:
        pts=[(x(a[0]),y(a[k])) for a in rows]
        g.curve(pts,col,2)
        for u,v in pts:g.dot(u,v,col)
    g.text(244,4,'Controller links',navy,10,True,'center')
    g.finish()


if __name__=='__main__':
    install()
    timeline()
    between()
    sweep()
    convergence()
