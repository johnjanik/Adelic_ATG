"""Vector figures for the full arithmetic orbit study. Requires ReportLab."""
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



def table(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def breakdown():
    g=Chart('balance.pdf','A sign reversal when all positions enter',165)
    g.text(4,147,'Every occurrence of the three marks at strength 1000',navy,12,True)
    row=next(r for r in table('currents') if r['strength']=='1000')
    x0=330
    for y,(field,name) in zip([112,79,42],[('size3','Three positions'),
                                              ('larger','Four or more'),
                                              ('marked','All sizes')]):
        a=float(row[field])
        x=x0+14*a
        col=teal if a>0 else rust
        g.text(5,y-3,name,navy,11,True)
        g.c.setFillColor(HexColor(col))
        g.c.rect(min(x,x0),y-8,abs(x-x0),16,stroke=0,fill=1)
        g.text(x+(7 if a>0 else -7),y-4,f'{a:+.2f}',col,11,True,'left' if a>0 else 'right')
    g.segment(x0,27,x0,133,navy,1)
    g.segment(5,61,466,61,grid,.9)
    g.text(4,5,'Estimated current in billionths per modular time, with original state weights',grey,10)
    g.finish()


def vertices():
    g=Chart('extra.pdf','The same loop with two extra positions',186)
    for dx,extra in [(0,False),(240,True)]:
        g.text(120+dx,167,'Five positions' if extra else 'Three positions',navy,12,True,'center')
        v=[(dx+50,58),(dx+120,133),(dx+190,58)]
        labels=['5/4','3/2','7/4'] if extra else ['1','6/5','7/5']
        if extra:
            for a,b in [(dx+27,125),(dx+213,125)]:
                for x,y in v:
                    g.segment(a,b,x,y,grey,.65)
            g.segment(dx+27,125,dx+213,125,grey,.65)
            for j,x in enumerate([dx+27,dx+213]):
                g.c.setFillColor(HexColor(grey))
                g.c.circle(x,125,15,fill=1,stroke=0)
                g.text(x,121,['1','15/8'][j],'#FFFFFF',10,True,'center')
        for j,(x,y) in enumerate(v):
            u,w=v[(j+1)%3]
            col=rust if extra else teal
            g.segment(u,w,x,y,col,2.25)
        for j,(x,y) in enumerate(v):
            g.c.setFillColor(HexColor(navy))
            g.c.circle(x,y,16,fill=1,stroke=0)
            g.text(x,y-3,labels[j],'#FFFFFF',11,True,'center')
        g.text(dx+120,15,'Negative loop sum' if extra else 'Positive loop sum',
               rust if extra else teal,11,True,'center')
    g.segment(240,4,240,182,grid)
    g.finish()


def calibration():
    g=Chart('crossing.pdf','The original calibration across the tested window',212)
    g.text(3,194,'Doubling ratio relative to the target 1/81',navy,12.6,True)
    g.text(3,173,'Millionths of a ratio unit. Shading covers both address signs at the grid points.',grey,10)
    rows=table('calibration')
    f=lambda r,key:(float(r[key])-1/81)*1e6
    x=lambda a:43+(a-996)*51.5
    y=lambda b:94+b/4
    for i in [-200,-100,0,100,200]:
        g.segment(x(996),y(i),x(1004),y(i),grid)
        g.text(35,y(i)-3,str(i),grey,9,False,'right')
    band=[]
    mid=[]
    for i in range(996,1005):
        pair=[r for r in rows if int(r['s'])==i]
        band.append((x(i),y(min(f(r,'lower') for r in pair)),y(max(f(r,'upper') for r in pair))))
        mid.append((x(i),y(f(pair[0],'ratio'))))
        g.text(x(i),20,str(i),navy,9.3,False,'center')
    g.c.setFillColor(HexColor('#CBE9E4'))
    path=g.c.beginPath()
    path.moveTo(band[0][0],band[0][1])
    for a,b,c in band: path.lineTo(a,b)
    for a,b,c in reversed(band): path.lineTo(a,c)
    path.close()
    g.c.drawPath(path,stroke=0,fill=1)
    g.segment(x(996),y(0),x(1004),y(0),rust,1.15)
    g.curve(mid,teal,2)
    for j in [2,6]:
        g.segment(mid[j][0],33,mid[j][0],158,navy,.85)
        g.dot(*mid[j],navy)
    g.text(249,3,'Preparation strength s',navy,10,True,'center')
    g.finish()


def intervals():
    g=Chart('ranges.pdf','Simultaneous statistical intervals by strength',197)
    g.text(3,179,'Unconditioned current in billionths per modular time',navy,12.2,True)
    rows=table('uniform')
    for j,(stat,name,col) in enumerate([('edge','Every marked edge',rust),('loops','Complete marked loops',teal)]):
        x0=51+j*236
        g.text(x0+84,154,name,col,11,True,'center')
        for u in range(-8,5,2):
            yy=108+9*u
            g.segment(x0-16,yy,x0+179,yy,navy if u==0 else grid,.9 if u==0 else .55)
            g.text(x0-23,yy-3,str(u),grey,9,False,'right')
        for r in rows:
            if r['statistic']!=stat: continue
            x=x0+(int(r['from'])-998)*50+6
            a=108+9*float(r['lower'])
            b=108+9*float(r['upper'])
            g.segment(x,a,x,b,col,2.3)
            for yy in (a,b): g.segment(x-6,yy,x+6,yy,col,1.6)
            g.text(x,19,r['from'],navy,9.4,False,'center')
    g.text(240,3,'Start of each one-unit interval in strength',navy,10,True,'center')
    g.finish()


def thresholds():
    g=Chart('scan.pdf','An integrated position response with both signs',218)
    rows=table('gap')
    g.text(4,199,'Two position thresholds at strength 1000',navy,12.5,True)
    g.text(4,181,'Integrated slope in billionths per modular time. Estimates at 101 gaps.',grey,10)
    x=lambda d:42+407*d/math.log(2)
    y=lambda r:130+15.5*r
    for r in [-6,-4,-2,0,2]:
        g.segment(x(0),y(r),x(math.log(2)),y(r),navy if r==0 else grid,.78)
        g.text(31,y(r)-3,str(r),navy,9,False,'right')
    for d in [0,.1,.2,.3,.4,.5,.6,math.log(2)]:
        g.text(x(d),18,'ln 2' if d>.68 else f'{d:g}',navy,9.5,False,'center')
    g.curve([(x(float(t['gap'])),y(float(t['response']))) for t in rows],blue,2.1)
    for i,dx,dy,col in [(32,-1,12,rust),(79,0,11,teal),(100,0,-14,rust)]:
        a=x(float(rows[i]['gap']))
        b=float(rows[i]['response'])
        g.dot(a,y(b),col)
        g.text(a+dx,y(b)+dy,f'{b:+.2f}',col,10,True,'center')
    g.text(245,3,'Separation in log density',navy,10,True,'center')
    g.finish()


if __name__=='__main__':
    install()
    breakdown()
    vertices()
    calibration()
    intervals()
    thresholds()
