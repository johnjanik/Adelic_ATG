"""Vector figures for the local modular response study. Requires ReportLab."""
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




def draw(rows,trials):
    install()
    g=sheet("response","Signed local mean and record signal in the 3/2 pair")
    labels=[(i/2,format(10**(i/2),'.2g')) for i in range(-4,1)]
    for j,title,levels in [(2,"Signed mean, log magnitude",[-28,-23,-18,-13,-8]),
                           (3,"Cell difference, log magnitude",[-52,-41,-30,-19,-8])]:
        data=[]
        for i,color in [(1,teal),(5,rust)]:
            xy=[(log10(r[1]),log10(abs(r[j]))) for r in rows if r[0]==i]
            data.append((xy,color))
        panel(g,(j-2)*246,title,"Contact strength   g",data,labels,levels)
    g.finish()

    g=sheet("scaling","Information in independent trials and cell energy cost")
    data=[]
    for i,color in [(1,teal),(3,blue),(5,rust)]:
        xy=[(log10(n),log10(d)) for r,n,shift,d,ap in trials if r==i]
        data.append((xy,color))
    panel(g,0,"Log of total relative entropy","Log of trial count",data,
          [(v,str(v)) for v in (0,3,6,9,12)],[-52,-39,-26,-13,0])
    grid=[(j/8,10**(-j/8)) for j in range(-32,1)]
    # Plotted against a decreasing width on a logarithmic axis.
    panel(g,246,"Log of relative energy cost","Cell width / initial width",
          [([(-x,log10(y)) for x,y in reversed(grid)],teal),
           ([(-x,2*log10(y)) for x,y in reversed(grid)],rust)],
          [(0,"1"),(1,"1/10"),(2,"1/100"),(3,"1/1,000"),(4,"1/10,000")],
          [0,2,4,6,8])
    g.finish()
