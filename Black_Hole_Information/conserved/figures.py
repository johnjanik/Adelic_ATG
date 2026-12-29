"""Vector figures for the arithmetic conservation study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log10, log2, exp, log1p, log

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




def draw(rows,tests):
    install()
    g=sheet('paths','Leading path and its characteristic scale')
    ticks=[(j,str(j)) for j in (8,10,12,14,16)]
    def survival(p):
        return [(8+i/40,exp(10**(8+i/40)*log1p(-p))) for i in range(321)]
    data=[(survival(rows[j][4]),col) for j,col in [(0,rust),(1,teal),(6,blue)]]
    panel(g,0,'Mean square of the fastest shift','Log base ten of step count',
          data,ticks,[0,.25,.5,.75,1])
    xy=sorted([(a,log10(h)) for a,b,lam,z,p,h in rows])
    ticks=[(j,str(j)) for j in (2,16,32,48,64)]
    panel(g,246,'Log base ten of half count','Numerator of  n / (n - 1)',
          [(xy,teal)],ticks,[10,14,18,22,26])
    g.finish()
    g=sheet('signals','Quantum covariance and the control from the conserved observable')
    ticks=[(j,str(2**j)) for j in (3,5,7,9,10)]
    data=[([(log2(x),v*1000) for x,c,v,lim in tests],teal),
          ([(3,1000*tests[0][3]),(10,1000*tests[0][3])],rust)]
    panel(g,0,'Imaginary covariance   x 1,000','Numerator cutoff',
          data,ticks,[30,32,34,36,38])
    d=log(1.5)
    def density(t):
        return (exp(min(d,d-t))-exp(max(0.,-t)))/(d*(exp(d)-1))
    xy=[(j*d/100,density(j*d/100)) for j in range(-100,101)]
    ticks=[(-d,'-d'),(-.2,'-0.2'),(0,'0'),(.2,'0.2'),(d,'d')]
    panel(g,246,'Density of the conserved clock','Logarithmic difference',
          [(xy,blue)],ticks,[0,.5,1,1.5,2,2.5])
    g.finish()
