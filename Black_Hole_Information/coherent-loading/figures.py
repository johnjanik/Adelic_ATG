"""Vector figures for the coherent loading study. Requires ReportLab."""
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


def circuit():
    g=Chart('route.pdf','A round trip through the marked code',132)
    g.text(1,116,'What is applied to a coherent input?',navy,13,True)
    xs=[36,126,240,354,444]
    args=[(70,'Mix ports',teal),(82,'Load labels',navy),(104,'Modular wait',rust),
          (82,'Undo labels',navy),(70,'Undo mix',teal)]
    for i,(x,(w,title,c)) in enumerate(zip(xs,args)):
        box(g,x,87,w,25,title,c)
        if i<4:
            left=x+w/2
            right=xs[i+1]-args[i+1][0]/2-1
            g.segment(left,87,right,87,grey,.9)
            g.curve([(right-4,90),(right,87),(right-4,84)],grey,1)
    g.text(36,58,'Neutral',teal,10,True,'center')
    g.text(240,58,'One bright and three dark levels',rust,10,True,'center')
    g.text(444,58,'Neutral',teal,10,True,'center')
    g.curve([(126,52),(126,35),(354,35),(354,52)],navy,1)
    g.text(240,15,'Keep the same arithmetic addresses until the inverse.',navy,10,True,'center')
    g.finish()


def mapping():
    g=Chart('labels.pdf','Six spare positions on one of the ten partner lists',193)
    g.text(0,177,'One example with partners at sites 1, 3 and 4',navy,13,True)
    for x,z in [(132,'After the neutral mix'),(355,'During the wait')]:
        g.text(x,150,z,teal,11,True,'center')
        for j in range(6):
            g.text(x+23*(j-2.5),132,str(j),grey,9,True,'center')
    for i,j in enumerate([0,1,3,4]):
        y=113-25*i
        g.text(0,y-3,'Ready' if not i else 'Port '+str(j),navy,10,True)
        g.segment(212,y,272,y,grey,1)
        g.curve([(267,y+4),(272,y),(267,y-4)],grey,1)
        for k in range(6):
            for x,up in [(132,j==k),(355,k in (1,3,4) and k!=j)]:
                g.c.setFillColor(HexColor((teal if x==132 else rust) if up else '#E3EAF0'))
                g.c.circle(x+23*(k-2.5),y,6.8,fill=1,stroke=0)
        g.text(442,y-3,'Bright' if not i else 'Dark',rust if not i else navy,10,True)
    g.text(0,4,'A filled circle in color is an upper level. The original data word stays fixed throughout.',grey,10)
    g.finish()


def flags():
    g=Chart('flags.pdf','Effect of an unknown initial flag level',193)
    g.text(1,178,'Channel error for an unobserved two-level flag',navy,13,True)
    for j,(label,c) in enumerate([('Wrong level with probability 2/3',rust),('Wrong level with probability 1/3',teal)]):
        x=39+231*j
        g.segment(x,153,x+16,153,c,2.4)
        g.text(x+21,150,label,navy,10,True)
    for t in [0,1/3,2/3]:
        y=42+129*t
        g.segment(38,y,451,y)
        g.text(28,y-3,'0' if t==0 else str(round(3*t))+'/3',grey,10,align='right')
    for i,label in enumerate(['Start','Quarter','Half','Three quarters','Full']):
        x=38+413*i/4
        g.segment(x,42,x,128)
        g.text(x,26,label,grey,10,align='center')
    for c,w in [(rust,2/3),(teal,1/3)]:
        pts=[(38+413*i/160,42+129*w*abs(np.sin(i*np.pi/80))) for i in range(161)]
        g.curve(pts,c,2)
        for x,y in pts[::40]:g.dot(x,y,c)
    g.text(245,3,'Fraction of one modular period',navy,10,True,'center')
    g.finish()


def gap():
    with open('orbit.csv', newline='') as inp:
        vals=[float(row['coherence_upper']) for row in csv.DictReader(inp)]
    g=Chart('gap.pdf','Uniform bounds on the coherence and doubling target',152)
    g.text(0,137,'How far is the original pulse from doubling resonance?',navy,13,True)
    x=lambda v:142+315*v/.21
    for v in [0,.05,.10,.15,.20]:
        g.segment(x(v),25,x(v),121,rust if v==.2 else grid,1.4 if v==.2 else .6)
        g.text(x(v),10,f'{v:g}',rust if v==.2 else grey,10,True,'center')
    for i,(label,b,c) in enumerate([('Doubling target',.2,rust),('Prime union bound',.186,grey),
                                     ('Cutoff 8',vals[1],blue),('Cutoff 48',vals[-1],teal)]):
        y=110-i*25
        g.text(1,y-3,label,navy,10,True)
        if i:
            g.segment(x(0),y,x(b),y,c,5)
        g.dot(x(b),y,c)
        g.text(x(b)-9,y+6,['0.200','0.186','0.142401','0.116752'][i],c,10,True,'right')
    g.finish()


if __name__=='__main__':
    install()
    circuit()
    mapping()
    flags()
    gap()
