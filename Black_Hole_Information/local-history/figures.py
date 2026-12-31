"""Vector figures for the local history study. Requires ReportLab."""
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


def history():
    goal=[(0,0),(.25,0),(.25,1),(.5,1),(.5,0),(1,0)]
    physical=[(float(a['fraction']),float(a['four_level'])) for a in rows('history')]
    axes('occupation','Two histories give the same phase and the same dwell time',
         [(goal,teal,'line'),(physical,rust,'line')],
         [(64,'Requested upper probability'),(275,'Four-level exchange')])
    curves=rows('curves')
    data=[(goal,grey,'dash')]
    for m,col in [(8,rust),(32,blue),(128,teal)]:
        data.append(([(float(r['fraction']),float(r['M'+str(m)])) for r in curves],col,'line'))
    axes('harmonics','Upper probability when the interval is specified in advance',data,
         [(48,'Target'),(157,'M = 8'),(265,'M = 32'),(367,'M = 128')])


def gap():
    data=rows('detuning')
    ideal=[(j/200,math.sin(math.pi*j/200)) for j in range(201)]
    curves=[(ideal,grey,'dash')]
    for key,col in [('imag',teal),('final_upper',rust)]:
        curves.append(([(j/200,float(a[key])) for j,a in enumerate(data)],col,'line'))
    axes('response','A gap sweep separates two returns that agree at calibration',curves,
         [(45,'Ideal sine'),(159,'Imaginary return'),(305,'Residual upper probability')],
         'Flag gap / calibrated gap',[(j/8,'%g'%(j/4)) for j in range(9)])
    tab=rows('band')
    data=[([( (float(r['gT'])-1)/9,1+float(r['log10_error_lower'])/32)
             for r in tab if float(r['half_width_over_gap'])==b],col,'points')
          for b,col in [(1.,teal),(.5,blue)]]
    axes('floor','Lower bound on worst vector error over a gap interval',data,
         [(63,'Half-width = calibrated gap'),(265,'Half-width = half the gap')],
         'Maximum transition strength times period',[(j/9,str(j+1)) for j in range(10)],
         [(1-j/32,'1' if j==0 else '1e-'+str(j)) for j in [0,8,16,24,32]])


def reach():
    g=Chart('reach.pdf','Records required within the region of influence',193)
    g.text(4,175,'Missing-signal test at one percent error in each direction',navy,12.3,True)
    x=lambda n:61+math.log10(n)*23.5
    for i in [0,3,6,9,12,15]:
        g.segment(x(10**i),40,x(10**i),156)
        g.text(x(10**i),25,'1' if i==0 else '1e'+str(i),grey,9.3,False,'center')
    for a,y in zip(rows('reach')[:4],[141,114,87,60]):
        n=int(a['copies'])
        col=teal if a['strength']=='140' else blue
        g.text(49,y-3,a['ratio'],col,10,True,'right')
        g.segment(x(1),y,x(n),y,col,8)
        g.text(x(n)+6,y-3,f'{n:.2e}',col,9.4,True)
    g.segment(x(49150),40,x(49150),156,rust,1.35)
    g.text(x(49150)+6,153,'49,150 sites in the example ball',rust,9.3,True)
    g.text(250,5,'Necessary marked records on a logarithmic scale',navy,10,True,'center')
    g.finish()


if __name__=='__main__':
    install()
    history()
    gap()
    reach()
