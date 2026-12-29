"""Vector figures for the arithmetic propagation study. Requires ReportLab."""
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



def draw(signals, tails, fronts, widths, packets):
    install()
    h=sheet('tails','Donor probabilities for fixed log displacements')
    ticks=[(i,str(i)) for i in (1,2,4,6,8,10)]
    for i,x,title,col,axis in [
        (2,0,'Increasing target depth',teal,[0,10,20,30,40,50]),
        (3,242,'Decreasing target depth',rust,[0,1,2,3,4,5,6])]:
        panel(h,x,title,'Distance = log n, varying n',
              [([(n,-log10(v[i])) for n,v in enumerate(tails,1)],col)],ticks,axis)
    h.finish()

    h=sheet('bounds','Minimum absolute signals and bounds on omitted terms')
    ticks=[(i,str(i)) for i in (0,2,4,6,8,10,12)]
    for i,x,title,col,levels in [
        (3,0,'Arm 2    /    increase',teal,[0,4,8,12,16]),
        (4,242,'Arm 3    /    decrease',rust,[0,8,16,24,32])]:
        panel(h,x,title,'Pulse strength',
              [([(s[0],1.e6*s[i]) for s in signals],col),
               ([(s[0],1.e6*s[i-2]) for s in signals],grey)],ticks,levels)
    h.finish()

    h=Chart('arrivals.pdf','Proven onset windows at separation twelve',170)
    x=lambda t:115+t*14
    h.text(4,155,'Comparison',navy,11,True)
    h.text(462,155,'Time in target units',navy,11,True,'right')
    for t in range(0,25,4):
        h.segment(x(t),24,x(t),144,grid,.65)
        h.text(x(t),8,str(t),grey,10,align='center')
    for i,(n,arm,rate,dist,a,b) in enumerate([s for s in fronts if s[3]==12]):
        label={'common':'Common','split':'Slower','fast':'Faster'}[n]
        y=136-i*18-(i//2)*7
        col=teal if arm==2 else rust
        h.text(4,y-3,f'{label}   /   arm {arm}',col,10,True)
        h.segment(x(a),y,x(b),y,col,4)
        h.segment(x(a),y-4,x(a),y+4,col,1.2)
        h.dot(x(b),y,col)
    h.finish()

    h=sheet('waves','A normalized current measurement on the ray')
    for x,title,limit in [(0,'Initial oscillations',12),(242,'Longer propagation',100)]:
        ticks=[(a,str(a)) for a in range(0,limit+1,3 if x==0 else 25)]
        panel(h,x,title,'Phase parameter',
              [([(s[0],s[1]) for s in packets if s[0]<=limit],blue)],
              ticks,[-.5,-.25,0,.25,.5,.75,1])
    h.finish()
