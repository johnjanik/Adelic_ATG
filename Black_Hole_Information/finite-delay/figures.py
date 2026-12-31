"""Vector figures for the finite-delay study. Requires ReportLab."""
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


def readout():
    g=Chart('readout.pdf','Opposite pulse probability contrast',171)
    g.text(4,151,'High-outcome contrast after half a unit of modular time',navy,12,True)
    g.text(4,132,'Original density cuts. Estimates in billionths of probability.',grey,10.5)
    data={t['score']:float(t['estimate']) for t in table('bounds')}
    x=lambda s:122+(s-998)*57
    y=lambda v:89+(v+2.35)*99
    for k in range(-270,-201,20):
        g.segment(58,y(k/100),347,y(k/100))
        g.text(47,y(k/100)-3,f'{k/100:.1f}',grey,9,False,'right')
    for s in (998,1000,1002):
        g.text(x(s),21,str(s),navy,10,False,'center')
    for key,lab,col in [('eight','8 bits',teal),('exact','Exact cuts',blue)]:
        pts=[(x(s),y(data[f'{key}_{s}_50'])) for s in (998,1000,1002)]
        g.curve(pts,col)
        for a,b in pts: g.dot(a,b,col)
        g.text(362,pts[-1][1]-3,lab,col,10.3,True)
    g.text(237,4,'Pulse magnitude',grey,10,True,'center')
    g.finish()


def levels():
    g=Chart('levels.pdf','Four positions in the test for the high outcome',169)
    g.text(4,151,'An orbit containing the high outcome',navy,12,True)
    g.text(4,130,'The first bit separates the low level. The final bit singles out the level at 9/5.',grey,10)
    xy=[(48,87),(48,37),(240,87),(240,37)]
    for i,(a,b) in enumerate(xy):
        for j,(x,y) in enumerate(xy[:i]):
            g.segment(a,b,x,y,teal if i-j==2 else grid,2.8 if i-j==2 else 1.5)
    for i,(a,b) in enumerate(xy):
        g.c.setFillColor(HexColor([rust,navy,navy,blue][i]))
        g.c.circle(a,b,17,fill=1,stroke=0)
        g.text(a,b-4,['1','6/5','3/2','9/5'][i],'#ffffff',11,True,'center')
    for j in (0,1):
        g.curve([(258,xy[j+2][1]),(346,62)],grey,1,True)
    g.text(143,95,'3/2 steps',teal,10,True,'center')
    g.c.setFillColor(HexColor('#EDF3F7'))
    g.c.roundRect(346,30,128,64,7,fill=1,stroke=0)
    for i,s in enumerate(['All additional','positions remain','in the pulse']):
        g.text(410,74-15*i,s,navy,10,True,'center')
    g.text(261,4,'Dashed lines represent all couplings to other positions.',grey,9.3,False,'center')
    g.finish()


def bounds():
    g=Chart('budget.pdf','Certified corrections to the four-position bound',157)
    g.text(4,138,'Upper bound per source in units of 0.001',navy,12,True)
    g.text(4,120,'The two positive charges allow the most unfavorable change of sign.',grey,10)
    x=lambda a:440+53*a
    data=max(float(t['upper']) for t in table('core'))*1000
    for j,(a,name,col) in enumerate([(data,'Four-position grid',teal),
                            (data+.12537,'With interpolation',teal),
                            (data+.12537+1.977102,'With all other positions',blue)]):
        y=91-32*j
        g.text(4,y-3,name,navy,10.8,True)
        g.c.setFillColor(HexColor(col))
        g.c.rect(x(a),y-7,x(0)-x(a),14,fill=1,stroke=0)
        g.text(x(a)-7,y-3,f'{a:.4f}',col,10,True,'right')
    g.segment(x(0),13,x(0),103,navy,1.2)
    g.text(x(0)+7,86,'0',navy,11,True)
    g.finish()


def costs():
    g=Chart('price.pdf','Shared amplitude price',181)
    g.text(4,162,'Separate coherent gate calls at unit distance',navy,12,True)
    g.text(4,143,'Shared amplitude bits per copy',grey,10)
    x=lambda n:41+29*(n-4)
    y=lambda h:32+2.9*h
    for h in (0,10,20,30):
        g.segment(x(4),y(h),x(18),y(h))
        g.text(30,y(h)-3,str(h),grey,9.5,False,'right')
    for n in range(4,19,2):
        g.text(x(n),17,str(n),navy,9.5,False,'center')
    pts=[(x(int(r['bits'])),y(float(r['separate_amplitudes']))) for r in table('prices')]
    g.curve(pts,teal)
    for a,b in pts: g.dot(a,b,teal)
    g.dot(*pts[3],rust)
    g.text(158,87,'13.93',rust,10.4,True,'center')
    g.text(244,2,'Real precision per coordinate in bits',grey,10,True,'center')
    g.finish()


if __name__=='__main__':
    install()
    readout()
    levels()
    bounds()
    costs()
