"""Vector figures for the modular overlap study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from csv import DictReader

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



def draw():
    install()
    with open("visibility.csv", newline="", encoding="utf-8") as f:
        data = [{k: float(v) for k, v in row.items()} for row in DictReader(f)]
    g = Chart("comparison.pdf", "Squared discrepancy and surviving signed response", 225)
    x = lambda v: 38 + 197*(v+1)
    y = lambda z: 39 + 70*z
    g.text(3,208,"Squared discrepancy at the first maximum of the resolved test",navy,12,True)
    for tick in (0, .5, 1, 1.5, 2):
        g.segment(x(-1), y(tick), x(1), y(tick))
        g.text(28, y(tick)-3, f"{tick:g}", align="right")
    for tick in (-1, -.5, 0, .5, 1):
        g.segment(x(tick), y(0), x(tick), y(2), grid, .6)
        g.text(x(tick), 23, f"{tick:g}", align="center")
    g.segment(x(-1), y(0), x(1), y(0), grey)
    for key, col, dash in [("resolved_sq",teal,False),("reduced_sq",rust,True)]:
        g.curve([(x(r["v"]),y(r[key])) for r in data],col,2.1,dash)
    g.curve([(248,177),(273,177)],teal,2)
    g.text(280,174,"Keep the digit in the flow",teal,10.5,True)
    g.curve([(248,158),(273,158)],rust,2,True)
    g.text(280,155,"Forget the digit first",rust,10.5,True)
    g.dot(x(0),y(1),navy)
    g.text(x(0)+8,y(1)+3,"Signal lost",navy,10,True)
    g.text(x(-1),5,"Reversed",grey,9.5)
    g.text(x(0),5,"Signed visibility",navy,10.5,True,"center")
    g.text(x(1),5,"Aligned",grey,9.5,align="right")
    g.finish()


if __name__ == "__main__":
    draw()
