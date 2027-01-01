"""Plot the two independent entropy checks from their CSV files."""
from pathlib import Path
import numpy as np
from reportlab import rl_config
from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

rl_config.useA85 = 0
base = Path(__file__).parent
ink,teal,rust,grey,line = '#142D42','#066B64','#9A401B','#435F72','#C9DAD9'
out = canvas.Canvas(str(base/'checks.pdf'),pagesize=(478,193),invariant=1)
out.setTitle("Averaging over replicas and reversing a current interaction")


def label(x,y,text,align="center",col=grey,bold=False,size=9):
    out.setFillColor(HexColor(col))
    out.setFont("Helvetica-Bold" if bold else "Helvetica",size)
    fn = {"left":out.drawString,"center":out.drawCentredString,"right":out.drawRightString}[align]
    fn(x,y,text)


def path(xs,ys,color,width=1.4,dots=False):
    out.setStrokeColor(HexColor(color))
    out.setFillColor(HexColor(color))
    out.setLineWidth(width)
    poly=out.beginPath()
    poly.moveTo(xs[0],ys[0])
    for x,y in zip(xs[1:],ys[1:]):
        poly.lineTo(x,y)
    out.drawPath(poly)
    if dots:
        for x,y in zip(xs,ys):
            out.circle(x,y,1.8,stroke=0,fill=1)


def guide(lo,hi,y,lab):
    path([lo,hi],[y,y],line,.6)
    label(lo-5,y-3,lab,"right",size=8.5)


def plot():
    a=np.genfromtxt(base/'powers.csv',names=True,delimiter=',')
    b=np.genfromtxt(base/'current.csv',names=True,delimiter=',')
    label(0,181,'A   Hiding one doubling record','left',ink,True,10.8)
    label(248,181,'B   Two nested current probes','left',ink,True,10.8)
    label(0,166,'Entropy gain  /  nats','left')
    label(248,166,'Entropy change  /  millionths of a nat','left')
    x=34+np.log2(a['n'][:11])*18
    y=lambda n:35+1800*n
    for i in [0,.02,.04,.06]:
        guide(34,214,y(i),f"{i:.2f}")
    path(x,y(a['gain'][:11]),teal,dots=True)
    for j in range(0,11,2):
        label(x[j],21,f"{int(a['n'][j])}",size=8.5)
    label(126,5,'Number of positions (log scale)')
    label(202,120,'Limit 0.05889','right',teal,True)
    mask=abs(b['epsilon'])<=.001
    xx=375+87000*b['epsilon'][mask]
    yy=lambda n:90+1.45*n
    for v in [-40,-20,0,20,40]:
        guide(288,462,yy(v),str(v))
    path(xx,yy(1.e6*b['matter'][mask]),rust,dots=True)
    path(xx,yy(1.e6*b['corrected'][mask]),teal,dots=True)
    for x1,s in [(288,'-1'),(375,'0'),(462,'1')]:
        label(x1,19,s,size=8.5)
    label(375,5,'Interaction strength x 1,000')
    label(293,112,'Corrected','left',teal,True)
    label(454,65,'Matter alone','right',rust,True)
    out.showPage()
    out.save()


if __name__=="__main__":
    plot()
