"""Vector figures for the modular current study. Requires ReportLab."""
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


def axes(name,title,series,labels,xlabel='Elapsed fraction of one period',ticks=None,ylabels=None):
    g=Chart(name+'.pdf',title,202)
    g.text(5,185,title,navy,12.6,True)
    x=lambda s:44+416*s
    y=lambda v:41+100*v
    for v,label in (ticks or [(j/8,('%g'%(j/8))) for j in range(9)]):
        g.segment(x(v),y(0),x(v),y(1))
        g.text(x(v),24,label,grey,9.6,False,'center')
    for j,label in (ylabels or [(k/4,'%g'%(k/4)) for k in range(5)]):
        g.segment(x(0),y(j),x(1),y(j))
        g.text(36,y(j)-3,label,grey,9.7,False,'right')
    for (pts,col,style),(left,label) in zip(series,labels):
        g.curve([(x(a),y(b)) for a,b in pts],col,2.0,style=='dash')
        if style=='points':
            for a,b in pts:
                g.dot(x(a),y(b),col)
        g.curve([(left,163),(left+14,163)],col,2,style=='dash')
        g.text(left+20,160,label,col,9.8,True)
    g.text(252,5,xlabel,navy,10,True,'center')
    g.finish()


def rows(fname):
    with open(fname+'.csv') as f:
        return list(csv.DictReader(f))


def orbit():
    g=Chart("orbit.pdf","Two arithmetic orders, one direction of circulation",168)
    g.segment(240,8,240,164)
    for dx,first,second in [(0,"6/5","7/6"),(240,"7/6","6/5")]:
        g.text(dx+120,149,first+" first",navy,12,True,"center")
        g.text(dx+120,8,"Return by the inverse of 7/5",grey,10,False,"center")
        g.text(dx+51,83,"× "+first,teal,10,True,"center")
        g.text(dx+190,83,"× "+second,teal,10,True,"center")
        nodes=[(dx+36,45,"1"),(dx+120,119,first),(dx+204,45,"7/5")]
        for i,(x,y,lab) in enumerate(nodes):
            a,b,_=nodes[(i+1)%3]
            t=math.atan2(b-y,a-x)
            def p(d,z=0):
                return (x+d*math.cos(t)-z*math.sin(t),y+d*math.sin(t)+z*math.cos(t))
            dist=math.hypot(a-x,b-y)-24
            col=teal if i<2 else rust
            g.curve([p(24),p(dist)],col,2)
            g.curve([p(dist-8,4),p(dist),p(dist-8,-4)],col,2)
            g.c.setFillColor(HexColor(navy))
            g.c.circle(x,y,18,fill=1,stroke=0)
            g.text(x,y-4,lab,"#FFFFFF",11.5,True,"center")
    g.finish()


def current():
    data=rows("current")
    g=Chart("circulation.pdf","Conditional modular current along the rising edges",217)
    g.text(6,198,"Conditional current per unit modular time",navy,12.6,True)
    g.text(6,178,"In millionths, 6/5 first. The 7/6 curve agrees to plotting accuracy.",grey,10)
    x=lambda s:45+413*s/3290
    y=lambda r:85+.62*r
    g.c.setFillColor(HexColor("#E1F2EF"))
    g.c.rect(x(6),y(-60),x(2960)-x(6),.62*180,fill=1,stroke=0)
    for j in [-60,0,60,120]:
        g.segment(x(0),y(j),x(3290),y(j),grey if j==0 else grid)
        g.text(36,y(j)-3,str(j),grey,9.6,False,"right")
    for j in [0,600,1200,1800,2400,2960,3290]:
        g.text(x(j),30,str(j),grey,9.6,False,"center")
    g.text(250,8,"Preparation strength s",navy,10,True,"center")
    g.segment(x(2960),y(-60),x(2960),y(120),teal,.7)
    g.text(61,58,"Refined calibration interval",teal,10,True)
    for cnd,col in [(lambda s:s<=2960,teal),(lambda s:s>=2960,rust)]:
        g.curve([(x(float(d['s'])),y(float(d["c_first"])*1e6))
                 for d in data if cnd(int(d["s"]))],col)
    g.dot(x(2970.888065),y(0),rust)
    g.text(447,143,"Zero near 2970.89",rust,9.8,True,"right")
    g.segment(438,136,x(2970.89)+3,92,rust,.8)
    g.finish()


def margins():
    data=rows("calibration")
    pts=[((int(d["s"])-2960)/330,float(d["margin_lower"])/.08) for d in data]
    axes("margin","Lower bound for the calibration margin",
         [(pts,teal,"points")],[(6,"23 grid points with the interpolation cost already deducted")],
         "Preparation strength s",[(k/6,str(2960+55*k)) for k in range(7)],
         [(i/4,"%g"%(i/50)) for i in range(5)])


def delay():
    data=rows("readout")
    def points(m):
        return [(float(d["t"])*2,(float(d["factor"])-1)*10)
                for d in data if d["middle"]==m and float(d["t"])<=.5]
    axes("delay","Probability difference divided by the initial linear prediction",
         [(points("6/5"),teal,""),(points("7/6"),rust,"dash")],
         [(6,"6/5 first"),(122,"7/6 first")],"Modular delay t",
         [(k/5,"%g"%(k/10)) for k in range(6)],[(i/5,"%.2f"%(1+i/50)) for i in range(6)])


def efficiency():
    from parity import freq
    rate=[float(sum(pair)/2) for pair in freq]
    def contrast(u):
        return math.prod(math.sin(u*r) for r in rate)
    end=math.pi/max(rate)
    peak=2197.7392
    g=Chart("parity-readout.pdf","Fraction of the available parity contrast",198)
    x=lambda u:49+409*u/end
    y=lambda f:43+304*f
    g.text(5,179,"Fraction of the available contrast with one common pulse",navy,12.6,True)
    for step in range(5):
        g.segment(x(0),y(step/10),x(end),y(step/10))
        g.text(39,y(step/10)-3,str(10*step)+"%",grey,9.6,False,"right")
    for u in [0,750,1500,2250,3000,end]:
        g.text(x(u),27,str(round(u)),grey,9.7,False,"center")
    g.text(250,6,"Readout strength u",navy,10,True,"center")
    g.segment(x(peak),y(0),x(peak),y(contrast(peak)),rust,1)
    g.curve([(x(u),y(contrast(u))) for u in [j*end/500 for j in range(501)]],teal)
    g.dot(x(peak),y(contrast(peak)),rust)
    g.text(x(peak)-10,109,"35.20%",rust,11,True,"right")
    g.text(x(peak)-10,92,"at u = 2197.74",rust,10,False,"right")
    g.finish()


if __name__=='__main__':
    install()
    orbit()
    current()
    margins()
    delay()
    efficiency()
