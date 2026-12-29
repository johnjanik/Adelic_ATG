"""Vector figures for the covariant detector study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log10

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
        self.c=Canvas(file,pagesize=(480,height),initialFontName="Regular")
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



def panel(g, x0, title, label, series, ticks, levels, digits=3):
    y0,y1=levels[0],levels[-1]
    low,high=ticks[0][0],ticks[-1][0]
    xx=lambda v:x0+37+181*(v-low)/(high-low)
    yy=lambda v:34+85*(v-y0)/(y1-y0)
    g.text(x0+5,136,title,navy,11,True)
    for v in levels:
        g.segment(xx(low),yy(v),xx(high),yy(v),navy if v==0 else grid)
        g.text(x0+31,yy(v)-3,f'{v:.{digits}g}',grey,9,align='right')
    for v,s in ticks:
        g.text(xx(v),19,s,grey,9,align='center')
    for data,color in series:
        pts=[(xx(u),yy(v)) for u,v in data]
        g.curve(pts,color)
        if len(pts)<20:
            for a,b in pts:
                g.dot(a,b,color)
    g.text(x0+126,2,label,navy,10,True,'center')


def sheet(file,title):
    g=Chart(file+'.pdf',title,152)
    g.segment(239,3,239,149)
    return g


def draw(q,a,b,d,g):
    install()
    ticks = [(.25,'0.25'),(.375,'0.375'),(.5,'0.5'),(.625,'0.625'),(.75,'0.75')]
    h = sheet('motion','Sensitivity and curvature at fixed probability and energy')
    panel(h,0,'Projective speed under dilation','Center in the unit interval',
          [([(s[0],s[9]) for s in g],teal)],ticks,[100,150,200,250,300])
    panel(h,242,'Absolute curvature x 1,000','Center in the unit interval',
          [([(s[0],-s[8]*1000) for s in g],rust)],ticks,[0,1,2,3,4,5])
    h.finish()
    h = sheet('errors','Reconstruction at a finite height cutoff')
    ticks = [(2,'2'),(8,'8'),(16,'16'),(24,'24'),(32,'32')]
    panel(h,0,'Mean squared error','Height cutoff',
          [([(s[0],s[5]) for s in a],teal)],ticks,[0,.04,.08,.12,.16,.2])
    panel(h,242,'Error divided by unit fraction','Height cutoff',
          [([(s[0],s[7]) for s in a],blue),
           ([(s[0],b[-1][2]) for s in a],rust)],ticks,[.1,.15,.2,.25,.3,.35])
    h.finish()
    h=sheet('prime-sets','How often none of the chosen primes divides the finite coordinate')
    ticks = [(log10(x),s) for x,s in [(4,'4'),(100,'100'),(10000,'10k'),(2000000,'2M')]]
    panel(h,0,'Fraction in the top shell','Largest allowed prime',
          [([(log10(s[0]),s[j]) for s in q],c) for j,c in [(1,teal),(2,blue),(3,rust)]],
          ticks,[0,.25,.5,.75,1])
    h.text(256,131,'Choice of primes',navy,11,True)
    for j,c,y,name in ((1,teal,103,'All primes'),(2,blue,77,'Primes equal to 1 mod 4'),
                       (3,rust,51,'Square indices in prime list')):
        h.segment(256,y+3,271,y+3,c,2.2)
        h.text(278,y,name,navy,9.7)
        h.text(474,y,'%.2f%%'%(q[-1][j]*100),c,10,True,'right')
    h.text(256,15,'Values at a cutoff of two million.',grey,10)
    h.finish()
    h=sheet('resonance','Quadratic threshold response for the trace-weighted interaction')
    h.text(3,136,'Threshold gain per squared amplitude, scaled by 100 million',navy,11,True)
    x=lambda a: 33+235*(a-2)/6
    y=lambda a: 32+86*a/6
    for z in (0,2,4,6):
        h.segment(x(2),y(z),x(8),y(z))
        h.text(24,y(z)-3,str(z),grey,9,align='right')
    for v in d[:7]:
        X=x(v[0])
        h.text(X,18,str(v[0]),grey,9,align='center')
        h.segment(X,y(0),X,y(v[2]*1.e8),teal,12)
    h.text(150,2,'Height cutoff',navy,10,True,'center')
    h.text(296,99,'One ratio dominates',teal,11,True)
    h.text(296,80,'The label 3/2 contributes',navy,10)
    h.text(296,65,'about 99.07% of this gain.',navy,10)
    h.text(296,35,'The other labels still matter',grey,10)
    h.text(296,21,'for resolving position.',grey,10)
    h.finish()
