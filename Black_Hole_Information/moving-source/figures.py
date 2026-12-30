"""Vector figures for the moving source study. Requires ReportLab."""
import math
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


def passage():
    g=Chart('passage.pdf','The early start and the later start',183)
    g.text(2,166,'The same receiver follows the early signal in both trials',navy,12,True)
    for y,t in [(118,'Delay d'),(52,'Later flight')]:
        g.segment(89,y,464,y,grid,1.6)
        g.c.setFillColor(HexColor('#E4F3F1'))
        g.c.rect(89,y-14,58,28,stroke=0,fill=1)
        g.text(118,y-3.3,'Contact',teal,10,True,'center')
        g.text(3,y-3.3,t,grey,10,True)
    for y,x in [(118,205),(52,396)]:
        box(g,x+28,y,96,24,'Read the tag',teal)
        g.segment(x-40,y+17,x-40,y-17,rust,1.5)
        g.text(x-40,y-31,'Late front',rust,9,True,'center')
    g.curve([(231,102),(424,68)],teal,1.3,True)
    g.curve([(164,102),(356,68)],rust,1.1,True)
    g.text(308,125,'Same contact in both trials',grey,10)
    g.text(308,109,'No relay during flight',grey,10)
    g.text(241,3,'Position on the selected right-moving line',navy,10,True,'center')
    g.finish()


def pair():
    g=Chart('pairs.pdf','Cost of increasing the arithmetic height',190)
    g.text(3,173,'A high conditional transfer probability can hide a rare start',navy,12,True)
    with open('bands.csv') as f:
        rows=list(csv.DictReader(f))
    for origin,low,high,label,field,color in [(49,-26,-19,'Lower event mass','mass',teal),
                                            (290,14,25,'Pulse strength','strength',rust)]:
        x=lambda h:origin+166*(math.log10(h)-math.log10(5000))/math.log10(200)
        y=lambda a:42+93*(a-low)/(high-low)
        g.text(origin+85,146,label,color,10,True,'center')
        for val in (low,low+int((high-low)*.5),high):
            g.segment(origin,y(val),origin+166,y(val))
            g.text(origin-7,y(val)-3,'1e'+str(val),grey,9,False,'right')
        for h,t in [(5000,'5k'),(50000,'50k'),(1000000,'1M')]:
            g.segment(x(h),42,x(h),135)
            g.text(x(h),28,t,grey,9,False,'center')
        pts=[(x(int(r['height'])),y(math.log10(float(r[field])))) for r in rows]
        g.curve(pts,color,1.6)
        for a,b in pts:g.dot(a,b,color)
    g.text(240,5,'Height threshold H on both panels',navy,10,True,'center')
    g.finish()


def shrink():
    g=Chart('shrink.pdf','Shrinking the contact at fixed strength',187)
    g.text(3,170,'Upper bound on the difference in arrival probabilities',navy,12,True)
    x=lambda j:57+391*j/40
    y=lambda a:40+94*(math.log10(a)+9)/6.4
    for j in [0,10,20,30,40]:
        g.segment(x(j),40,x(j),134)
        g.text(x(j),24,str(j),grey,10,False,'center')
    for i in [3,5,7,9]:
        g.segment(x(0),y(10**-i),x(40),y(10**-i))
        g.text(48,y(10**-i)-3,'1e-'+str(i),grey,10,False,'right')
    with open('shrinking.csv') as f:
        rows=list(csv.DictReader(f))
    pts=[(x(i),y(float(r['contrast_upper']))) for i,r in enumerate(rows[:41])]
    g.curve(pts,teal)
    g.dot(*pts[20],teal)
    g.text(263,101,'At 20, below 0.000001454',teal,10,True)
    g.text(246,5,'Number of halvings of the original interval',navy,10,True,'center')
    g.finish()


if __name__=='__main__':
    install()
    passage()
    pair()
    shrink()
