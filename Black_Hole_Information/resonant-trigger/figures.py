"""Vector figures for the resonant trigger study. Requires ReportLab."""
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


def link(g,x,y,w,y2,col=grey):
    g.segment(x,y,w,y2,col,1.1)
    g.curve([(w-5,y2+3),(w,y2),(w-5,y2-3)],col,1.05)


def split():
    g=Chart('split.pdf','Timing and modular energy enter through different channels',145)
    g.text(4,128,'Two inputs to a coherent trigger',navy,13,True)
    box(g,78,92,146,28,'3/2 timing records',teal)
    box(g,78,40,146,28,'Coherent supply',blue)
    box(g,265,66,115,42,'Fixed receiver',navy)
    link(g,152,92,204,76,teal)
    link(g,152,40,204,56,blue)
    link(g,324,66,363,66)
    box(g,422,66,110,27,'21/20 flip',rust)
    g.text(169,103,'When to flip',teal,10,True)
    g.text(169,24,'Energy and phase',blue,10,True)
    g.text(422,95,'Bright only',rust,10,True,'center')
    g.text(422,36,'Dark unchanged',grey,10,False,'center')
    g.finish()


def axes(g,bottom,top):
    x=lambda z:43+204*z
    y=lambda z:bottom+(top-bottom)*z
    for r in [0,.5,1,1.5,2]:
        g.segment(x(r),bottom,x(r),top)
        g.text(x(r),bottom-16,f'{r:g}',grey,10,False,'center')
    for r in [0,.5,1]:
        g.segment(x(0),y(r),x(2),y(r))
        g.text(x(0)-9,y(r)-3,f'{r:g}',grey,10,False,'right')
    g.text(247,4,'Time divided by the first peak time',navy,10,True,'center')
    return x,y


def legend(g,x,y,col,txt):
    g.segment(x,y,x+15,y,col,2.2)
    g.text(x+20,y-3,txt,navy,9.3,True)


def wave():
    g=Chart('waves.pdf','Two ways to trigger the flip',206)
    g.text(4,189,'Bright flip probability in the large-bank limit',navy,13,True)
    legend(g,40,165,teal,'Threshold receiver')
    legend(g,187,165,blue,'Additive receiver')
    legend(g,337,165,rust,'Idle, both designs')
    x,y=axes(g,39,143)
    with open('clock.csv') as f:
        curve=[(x(float(a['time_over_peak'])),y(float(a['transfer']))) for a in csv.DictReader(f)]
    with open('wave.csv') as f:
        soft=[(x(float(a['time_over_peak'])),y(float(a['ideal']))) for a in csv.DictReader(f)]
    g.curve(soft,blue,2.2)
    g.curve(curve,teal,2)
    g.curve([(x(0),y(0)),(x(2),y(0))],rust,1.5,True)
    g.finish()


def counts():
    g=Chart('sensitivity.pdf','Launch errors in the additive model',205)
    g.text(4,188,'Additive receiver with 100,000 timing records',navy,13,True)
    legend(g,42,165,blue,'Active')
    legend(g,154,165,rust,'Idle')
    legend(g,269,165,grey,'Infinite bank, active')
    x,y=axes(g,39,143)
    with open('wave.csv') as f:
        rows=list(csv.DictReader(f))
    for key,col in [('ideal',grey),('active_100k',blue),('idle_100k',rust)]:
        pts=[(x(float(a['time_over_peak'])),y(float(a[key]))) for a in rows]
        g.curve(pts,col,1.6 if key=='ideal' else 2.3,key=='ideal')
    g.finish()


def ladder():
    g=Chart('visibility.pdf','Recovery of coherence by a sine supply',184)
    g.text(4,167,'Loss of visibility on the pointer and flag',navy,13,True)
    x=lambda m:50+math.log2(m)*40
    y=lambda z:42+(math.log10(z)+5.5)*18
    for m in [1,4,16,64,256,1024]:
        g.segment(x(m),42,x(m),141)
        g.text(x(m),26,str(m),grey,10,False,'center')
    for j in range(6):
        g.segment(x(1),y(10**-j),x(1024),y(10**-j))
        g.text(42,y(10**-j)-3,('1' if j==0 else '1e-'+str(j)),grey,9.5,False,'right')
    pts=[(x(m),y(1-math.cos(math.pi/(m+1)))) for m in range(1,1025)]
    g.curve(pts,teal)
    with open('ladder.csv') as f:
        for a in csv.DictReader(f):
            g.dot(x(int(a['occupied_levels'])),y(1-float(a['visibility'])),teal)
    g.text(229,109,'314 levels retain over 99.995% visibility',teal,10,True)
    g.text(245,5,'Occupied energy levels',navy,10,True,'center')
    g.finish()


def periods():
    g=Chart('periods.pdf','Loading and accumulated phase over five periods',211)
    g.text(4,194,'Five loads and one decoded quarter-turn in the large-bank limit',navy,13,True)
    x=lambda t:39+41*t
    y=lambda a:42+98*a
    g.segment(40,170,54,170,teal,2)
    g.text(60,167,'Bright flip probability',teal,10,True)
    g.segment(215,170,229,170,rust,2)
    g.text(235,167,'Accumulated phase / quarter-turn',rust,10,True)
    for j in range(6):
        g.segment(x(j*2),y(0)-4,x(j*2),y(1)+3)
        g.text(x(j*2),24,str(j),grey,10,False,'center')
        g.text(31,y(j/5)-3,f'{j/5:g}',grey,9.5,False,'right')
        g.segment(x(0),y(j/5),x(10),y(j/5))
    with open('direct.csv') as f:
        rows=list(csv.DictReader(f))
    for key,col in [('bright_up',teal),('phase_over_quarter',rust)]:
        pts=[(x(float(a['time_over_peak'])),y(float(a[key]))) for a in rows]
        g.curve(pts,col,1.9)
    for j in range(6):
        g.dot(x(j*2),y(j/5),rust)
    g.text(244,4,'Elapsed periods',navy,10,True,'center')
    g.finish()


if __name__=='__main__':
    install()
    split()
    wave()
    counts()
    ladder()
    periods()
