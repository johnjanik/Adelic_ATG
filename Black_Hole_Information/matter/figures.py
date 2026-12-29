"""Vector figures for the arithmetic matter study. Requires ReportLab."""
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


def draw(a,b,g,d,e,f):
    install()
    h=sheet('transfer','Three-copy transfer and relaxation')
    panel(h,0,'Change in upper probability x 10,000','Auxiliary exponent',
          [([(s[0],s[3]*1e4) for s in a[2::3]],teal)],
          [(0,'0'),(.25,'0.25'),(.5,'0.5'),(.75,'0.75'),(1,'1')],[-1.5,-1,-.5,0,.5,1,1.5])
    panel(h,242,'Upper weight within the pair','Number of contacts',
          [([(log10(s[1]),s[4]) for s in b if s[0]==1 and s[1]>0],rust)],
          [(log10(x),f'{x:,}') for x in (1,16,256,1024,16384)],[.18,.22,.26,.3,.34])
    h.finish()

    h=sheet('correlation','Reading a hidden correlation')
    ticks=[(-1,'-1'),(-.5,'-0.5'),(0,'0'),(.5,'0.5'),(1,'1')]
    panel(h,0,'Change in upper probability (%)','Signed coherence',
          [([(s[0],100*s[2]) for s in g[1::3]],teal)],
          ticks,[-2.5,-1.25,0,1.25,2.5])
    panel(h,242,'Minimum cost in millinats','Signed coherence',
          [([(s[0],1000*s[3]) for s in g[1::3]],blue)],ticks,[0,10,20,30])
    h.finish()

    h=sheet('dilation','Approximately stationary measurements')
    ticks=[(log10(x),str(x)) for x in (2,8,32,128,512)]
    panel(h,0,'Probability bias','Logarithmic width',
          [([(log10(v[0]),v[2]) for v in f],teal)],ticks,[0,.1,.2,.3])
    panel(h,242,'Log of length times null energy','Logarithmic width',
          [([(log10(v[0]),v[5]) for v in f],rust)],ticks,[-50,100,250,400,550])
    h.finish()

    h=sheet('energy','Null energy of two local experiments')
    panel(h,0,'Length times null energy','Exchange angle / pi',
          [([(s[0]/3.141592653589793,s[2]) for s in d],rust)],
          [(0,'0'),(.125,'1/8'),(.25,'1/4'),(.375,'3/8'),(.5,'1/2')],[0,1,2,3,4])
    panel(h,242,'Length times null energy','Auxiliary exponent',
          [([(s[0],s[2]) for s in e],blue)],
          [(x,str(x)) for x in (.4,.5,.6,.7,.8,.9,1)],[0,4,8,12,16])
    h.finish()
