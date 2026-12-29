"""Vector figures for the continuous interaction study. Requires ReportLab."""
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




def draw(heights,windows,grid,pulses,energy):
    install()
    h=Chart('contact.pdf','Localization width with a fixed interaction',153)
    h.text(7,138,'Width at fixed operator accuracy',navy,11,True)
    xx=lambda t:32+2.44*t
    yy=lambda w:31+1.56*w
    for a in [0,15,30,45,60]:
        h.segment(xx(0),yy(a),xx(100),yy(a))
        h.text(25,yy(a)-3,str(a),grey,9,align='right')
    for t in range(0,101,20):
        h.text(xx(t),17,str(t),grey,9,align='center')
    for i,col in [(2,teal),(1,rust),(3,grey)]:
        h.curve([(xx(s[0]),yy(s[i])) for s in windows],col,1.6,i==3)
    h.text(155,2,'Time',navy,10,True,'center')
    h.segment(297,3,297,129)
    for i,(col,label) in enumerate([(teal,'Upper bound'),(grey,'Slope 1/2'),(rust,'Lower bound')]):
        u=112-23*i
        h.segment(312,u,334,u,col,2)
        h.text(343,u-3,label,navy,10)
    h.text(312,35,'Unit interval, coupling 8',grey,10)
    h.text(312,16,'Tolerance 0.0028',grey,10)
    h.finish()

    h=sheet('boxes','Two checks of spectral bounds')
    ticks=[(i,str(i)) for i in (2,6,12,16,20)]
    panel(h,0,'Finite boxes    /    height 3','Exponent box side',
        [([(r[0],1e3*r[j]) for r in grid],col) for j,col in ((4,teal),(3,blue),(5,rust))],
        ticks,[3,5,7,9,11,13])
    data=[(s[0],s[4]*1.e-11) for s in heights if s[0]>=8]
    ticks=[(log10(i),str(i)) for i in (8,16,32,64,128,256)]
    panel(h,242,'Diameter lower bound','Numerator cutoff',
         [([(log10(a),x) for a,x in data],teal)],ticks,[35,36,37,38,39])
    h.finish()

    h=sheet('packets','Selected parts of the arithmetic response')
    ticks=[(i,str(i)) for i in (-5,-2.5,0,2.5,5)]
    panel(h,0,'Three selected components','Offset from the center',
          [([(s[0],s[3]) for s in pulses],teal)],ticks,[-.3,-.15,0,.15,.3])
    panel(h,242,'Faster component    /    x 1,000','Offset from the center',
          [([(s[0],1.e3*s[3]) for s in pulses if 2<=s[0]<=4.5],rust)],
          [(i,str(i)) for i in (2,2.5,3,3.5,4,4.5)],[-2,-1,0,1,2])
    h.finish()

    h=sheet('energy','Spread in support and spread in energy')
    ticks=[(i,str(i)) for i in (0,1000,2500,4000,5000)]
    panel(h,0,'Ballistic contribution to width','Time',
          [([(s[0],s[4]) for s in energy],teal)],ticks,[0,50,100,150,200])
    panel(h,242,'Standard deviation of energy location','Time',
          [([(s[0],s[2]) for s in energy],rust)],ticks,[0,1,2,3,4])
    h.finish()
