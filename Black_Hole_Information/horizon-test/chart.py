"""Vector comparison of the predicted and measured spin curves."""
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from math import sin, pi
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
import reportlab


def draw(probe, kerr):
    path=Path("/usr/share/fonts/truetype/liberation")
    if (path/"LiberationSans-Regular.ttf").exists():
        a,b=path/"LiberationSans-Regular.ttf",path/"LiberationSans-Bold.ttf"
    else:
        path=Path(reportlab.__file__).parent/"fonts"
        a,b=path/"Vera.ttf",path/"VeraBd.ttf"
    pdfmetrics.registerFont(TTFont("ChartRegular",str(a)))
    pdfmetrics.registerFont(TTFont("ChartBold",str(b)))
    c=canvas.Canvas("spin.pdf",pagesize=(494,194),initialFontName="ChartRegular")
    c.setTitle("Kerr area and arithmetic entropy at fixed mass")
    navy, teal, rust, grey = "#142D42","#066F67","#AC451F","#425D6B"
    def label(x,y,t,size=10,color=navy,bold=False,align="left"):
        c.setFillColor(HexColor(color))
        c.setFont("ChartBold" if bold else "ChartRegular",size)
        getattr(c,{"left":"drawString","right":"drawRightString",
                   "center":"drawCentredString"}[align])(x,y,t)
    def line(x,y,x1,y1,color,w=.7):
        c.setStrokeColor(HexColor(color));c.setLineWidth(w);c.line(x,y,x1,y1)
    xx=lambda z: 33+316*z
    yy=lambda r: 30+142*r
    label(1,184,"Fraction of the zero-spin value",10,grey,True)
    for y in range(5):
        line(xx(0),yy(y/4),xx(1),yy(y/4),"#C9DAD9")
        label(25,yy(y/4)-3.2,f"{25*y}%",9,grey,False,"right")
    for j in range(6):
        label(xx(j/5),16,f"{j/5:.1f}",9,grey,False,"center")
    label(xx(.5),2,"Dimensionless spin j",10,grey,True,"center")
    line(xx(0),yy(0),xx(0),yy(1),grey)
    line(xx(0),yy(0),xx(1),yy(0),grey)
    c.setDash(2,2)
    line(xx(.8),yy(0),xx(.8),yy(1),grey)
    c.setDash()
    for f,color in [(kerr,teal),(lambda j:probe(j)/probe(0),rust)]:
        path=c.beginPath()
        for k in range(501):
            j=sin(k*pi/1000)
            (path.moveTo if k==0 else path.lineTo)(xx(j),yy(f(j)))
        c.setLineWidth(2.2);c.setStrokeColor(HexColor(color));c.drawPath(path)
        c.setFillColor(HexColor(color));c.circle(xx(.8),yy(f(.8)),3,stroke=0,fill=1)
    label(364,165,"AT SPIN 0.8",9,grey,True)
    label(364,141,"80.00%",17,teal,True)
    label(364,126,"Kerr area",10,teal,True)
    label(364,113,"Maximal positive flip",9,grey)
    label(364,102,"probability as well",9,grey)
    label(364,72,"46.88%",17,rust,True)
    label(364,57,"Probe entropy",10,rust,True)
    label(364,44,"Assumes spin equals",9,grey)
    label(364,33,"occupation imbalance",9,grey)
    c.showPage();c.save()
