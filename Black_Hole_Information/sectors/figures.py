"""Vector figures for the matter sector study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log10, log2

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




def draw(shapes,sizes,pairs,estimates,constants):
    install()
    g=sheet('distribution','Reference weight and sector speed')
    g.text(5,136,'Third-arm probability    /    percent',navy,11,True)
    for y in (0,20,40,60):
        g.segment(32,34+y*1.19,223,34+y*1.19)
        g.text(26,31+y*1.19,str(y),grey,9,align='right')
    for i,row in enumerate(sizes):
        x=41+21*i
        g.segment(x,34,x,34+119*row[2],teal if i<8 else grey,12)
        g.text(x,19,row[0],grey,9,align='center')
    g.text(126,2,'Number of sites',navy,10,True,'center')
    g.text(247,136,'Excess over one    /    x 1,000',navy,11,True)
    for y in (0,3,6,9):
        g.segment(269,34+y*9.4,465,34+y*9.4)
        g.text(262,31+y*9.4,str(y),grey,9,align='right')
    for i,row in enumerate(sizes[:-1]):
        x=279+25*i
        g.text(x,19,row[0],grey,9,align='center')
        a,b=34+9400*(row[4]-1),34+9400*(row[5]-1)
        g.segment(x,a,x,b,grey,1.4)
        g.dot(x,b,rust)
        g.dot(x,a,blue)
    g.text(365,2,'Number of sites',navy,10,True,'center')
    g.finish()

    g=sheet('pairs','The six possible two-site sectors')
    ticks=list(enumerate([r[0] for r in pairs]))
    for offset,title,idx,level,col in [(0,'Speed excess    /    x 1,000',3,6,rust),
                                        (242,'Endpoint signal    /    x 1,000',7,15,teal)]:
        g.text(5+offset,136,title,navy,11,True)
        for i in range(4):
            y=34+i*28
            g.segment(34+offset,y,222+offset,y)
            g.text(27+offset,y-3,str(level*i//3),grey,9,align='right')
        for i,name in ticks:
            x=47+32*i+offset
            g.text(x,19,name,grey,9,align='center')
            y=34+84000*pairs[i][idx]/level
            g.segment(x,34,x,y,col,1.6)
            g.dot(x,y,col)
        g.text(offset+126,2,'Ratio',navy,10,True,'center')
    g.finish()

    g=sheet('precision','Finite observation of the third arm')
    for offset,title,idx,col in [(0,'Probability error bound',3,teal),
                                 (242,'Vector error bound',4,rust)]:
        panel(g,offset,title,'Log base two of query height',
              [([(log2(s[0]),-log10(s[idx])) for s in estimates],col)],
              [(i,str(i)) for i in (3,6,10,14,18,20)],[0,1,2,3,4,5])
    g.finish()

    g=sheet('coefficient','Partial sums and limiting coefficient')
    ticks=[(log2(a),str(a)) for a in (8,16,32,64,128,256)]
    for offset,title,idx,col,levels in [
            (0,'Lower bound    /    B x 1,000',3,teal,[3.2,3.3,3.4,3.5,3.6]),
            (242,'Upper bound    /    B x 1,000',4,rust,[0,50,100,150,200])]:
        panel(g,offset,title,'Numerator cutoff',
              [([(log2(s[0]),1000*s[idx]) for s in constants if s[0]>=8],col)],
              ticks,levels)
    g.finish()
