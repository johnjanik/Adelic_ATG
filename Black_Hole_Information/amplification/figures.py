"""Vector figures for the coherent amplification study. Requires ReportLab."""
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



def table(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def apparatus():
    c=Chart('pointer.pdf','One meter with one forward clock on each fresh record',141)
    def box(x,y,w,s,col=teal,bg='#EDF6F4'):
        c.c.setFillColor(HexColor(bg))
        c.c.roundRect(x-w/2,y-10,w,20,4,fill=1,stroke=0)
        c.text(x,y-3.4,s,col,10,True,'center')
    c.text(0,125,"ONE CONTACT PAIR",navy,10,True)
    c.text(479,125,"Repeat on fresh inputs in groups of 16",grey,10,False,"right")
    c.segment(74,94,392,94,navy,1.4)
    c.segment(74,39,408,39,teal,1.6)
    c.text(0,91,'New triple',navy,11,True)
    c.text(0,36,'One meter',teal,11,True)
    box(122,94,70,'Local signs',blue,"#EDF0FA")
    box(263,94,83,'Clock for t',rust,"#F9EFE8")
    for x,sign in [(185,'Reverse'),(341,'Apply')]:
        c.segment(x,94,x,39,teal,1.4)
        c.dot(x,94,teal)
        c.text(x,104,"Q",teal,10,True,"center")
        box(x,39,59,sign)
    c.text(263,59,"same rotation",grey,10,False,"center")
    c.text(400,91,"Discard triple",navy,10,True)
    c.text(417,36,"Keep phase",teal,10,True)
    c.text(0,5,"The two rotations cancel if the clock is frozen. Only arm one touches the meter.",grey,10.5)
    c.finish()


def gridplot():
    c=Chart('signal.pdf','Signed rate of the four specified positions',177)
    x=lambda t: 51+(t+.5)*403
    y=lambda g: 33+106*(g-4)/.5
    c.text(0,162,"RATE IN BASE UNITS   /   THOUSANDTHS",navy,10,True)
    for v in [4,4.125,4.25,4.375,4.5]:
        c.segment(x(-.5),y(v),x(.5),y(v))
        c.text(43,y(v)-3,'%.3f'%v,grey,9,False,"right")
    for t in [-.5,-.25,0,.25,.5]:
        c.text(x(t),19,'%g'%t,grey,10,False,"center")
    c.segment(x(0),y(4),x(0),y(4.5),grey,.6)
    for i,s,col in [(0,998,rust),(1,1000,blue),(2,1002,teal)]:
        pts=[(x(int(r['thirtytwo_t'])/32),y(500*(float(r['lower'])+float(r['upper']))))
             for r in table('edge') if int(r['four_s'])==4*s]
        c.curve(pts,col,1.9,i==1)
        c.dot(pts[16][0],pts[16][1],col)
        c.text(300+62*i,162,'s = '+str(s),col,10,True)
    c.text(251,2,"Signed modular delay",grey,10,True,"center")
    c.finish()


def visibility():
    from math import sin, pi
    c=Chart('contrast.pdf','Conservative lower bound on pointer signal',166)
    x=lambda u: 39+403*u/1.6
    y=lambda v: 31+103*v
    c.text(0,151,'SIGNED MEAN OF THE POINTER READING',navy,10,True)
    for i in range(5):
        v=i/4
        c.segment(x(0),y(v),x(1.6),y(v))
        c.text(31,y(v)-3,'%.2f'%v,grey,9,False,'right')
        c.text(x(i*.4),17,'%g'%(i*.4),grey,10,False,'center')
    u0=1.37
    c.segment(x(u0),y(0),x(u0),y(1),rust,1)
    def signal(u):
        return min(sin(1.092*u),sin(1.204*u))*(1-2*1.2e-5*1e13/2**35*u)
    c.curve([(x(i/200),y(signal(i/200))) for i in range(321)],teal,2.4)
    c.dot(x(u0),y(signal(u0)),rust)
    c.text(x(u0)-6,60,'Target 1.37',rust,10.5,True,'right')
    c.text(x(.8),1,'N times effective delay, in tens of trillions',grey,10,True,'center')
    c.finish()


if __name__=='__main__':
    install()
    apparatus()
    gridplot()
    visibility()
