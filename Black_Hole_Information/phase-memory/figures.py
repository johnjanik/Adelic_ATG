"""Vector figures for the phase memory study. Requires ReportLab."""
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


def dynamics():
    progress=rows('progress')
    axes('growth','A qubit gathers a phase from successive weak exchanges',
         [([(float(d['fraction']),float(d[k])) for d in progress],col,style)
          for k,col,style in [('contrast',teal,'line'),('population',rust,'dash')]],
         [(82,'Signed phase contrast'),(278,'Upper probability')],
         'Fraction of the direct input stream')
    tab=rows('fringe')
    axes('comparison','Reversing the pulse exchanges the two outcomes',
         [([(float(d['fraction']),float(d['flag'])) for d in tab if d['polarity']==sign],col,style)
          for sign,col,style in [('1',teal,'line'),('-1',rust,'dash')]],
         [(62,'Positive pulse'),(292,'Reversed pulse')],
         'Relative phase around the loop, in turns',[(i/8,str(i/8)) for i in range(9)])
    tab=rows('steady')
    axes('stationary','Long-time contrast from one unchanged exchange',
         [([(i/160,-float(d['signed_contrast'])/.02) for i,d in enumerate(tab)],blue,'line')],
         [(60,'Magnitude in the stationary state of a direct 21/20 receiver')],
         'Contact angle divided by the angle of maximum contrast',
         [(i/8,('1' if i==4 else '1e'+str(i-4))) for i in range(9)],
         [(i/4,('%g'%(i*.005))) for i in range(5)])


def count():
    g=Chart('bounds.pdf','Necessary and sufficient input counts',200)
    g.text(5,182,'How many records give one percent trace distance?',navy,12.4,True)
    x=lambda n:126+(math.log10(int(n))-10)*39
    g.dot(132,158,blue)
    g.dot(287,158,teal)
    g.text(141,155,'Necessary',blue,10,True)
    g.text(296,155,'Sufficient for this route',teal,10,True)
    for i in [10,12,14,16,18]:
        g.segment(x(10**i),33,x(10**i),141)
        g.text(x(10**i),17,'1e'+str(i),grey,10,False,'center')
    two=[r for r in rows('prices') if r['s']=='140']
    univ=[r for r in rows('universal') if r['s']=='140' and r['route']=='even_reset']
    entries=[('Direct 21/20',two[0]),('7/6 and 10/9',two[1]),
             ('6/5 and 8/7',univ[0]),('Three marks',rows('paths')[1])]
    for i,(label,row) in enumerate(entries):
        y=127-i*27
        g.text(108,y-3,label,navy,10.7,True,'right')
        a,b=x(row['n_lower']),x(row['n_sufficient'])
        g.segment(a,y,b,y,grey,2)
        g.dot(a,y,blue)
        g.dot(b,y,teal)
    g.finish()


def routes():
    g=Chart('network.pdf','Two routes to one modular frequency',183)
    g.text(5,165,'Two routes to the same local reference',navy,12.4,True)
    pos=[(38,80),(441,80),(296,80),(161,126)]
    def link(i,j,label,col,x,y):
        a,b=pos[i]
        r,t=pos[j]
        ang=math.atan2(t-b,r-a)
        u,v=math.cos(ang),math.sin(ang)
        p,q=r-18*u,t-18*v
        g.segment(a+17*u,b+17*v,p,q,col,1.65)
        for z in [-1,1]:
            g.segment(p,q,p-8*u+z*4*v,q-8*v-z*4*u,col,1.65)
        g.text(x,y,label,col,10.3,True,'center')
    link(0,2,'6/5',teal,161,66)
    link(0,3,'7/5',rust,91,113)
    link(3,2,'6/7',rust,240,114)
    link(2,1,'7/8',navy,368,90)
    for (x,y),lab in zip(pos,['1','21/20','6/5','7/5']):
        g.c.setFillColor(HexColor(navy))
        g.c.circle(x,y,16,stroke=0,fill=1)
        g.text(x,y-3.2,lab,'#FFFFFF',9.3,True,'center')
    g.text(38,47,'Ready',navy,10,True,'center')
    g.text(441,47,'Flag',navy,10,True,'center')
    g.text(240,24,'The upper path uses three marks. The straight path uses two.',grey,10.4,False,'center')
    g.text(240,8,'Arrows show ratios of successive weights. The paths share the final transition.',grey,10,False,'center')
    g.finish()


if __name__=='__main__':
    install()
    dynamics()
    count()
    routes()
