"""Vector figures for the rejected-sector study. Requires ReportLab."""
from math import sin, cos, pi
from pathlib import Path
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



def draw():
    install()
    g = Chart("cuts.pdf", "A position test distinguishes the two transfers", 208)
    x = lambda t: 33+415*t
    y = lambda z: 40+123*z
    g.text(33, 192, "Probability of reaching the specified clock position", navy, 11, True)
    for t in (0, .25, .5, .75, 1):
        g.segment(x(t), y(0), x(t), y(1))
        g.segment(x(0), y(t), x(1), y(t))
        g.text(26, y(t)-3, f"{t:g}", grey, 9, align="right")
        g.text(x(t), 25, f"{t:g}", grey, 9, align="center")
    g.text(x(.5), 6, "Time as a fraction of the transfer time", navy, 10, True, "center")
    for k, (label, color) in enumerate((("00 to 11, both", blue), ("01 to 10, original", teal),
                                         ("01 to 10, rotated", rust))):
        u=33+k*142
        g.segment(u,179,u+15,179,color,2.4)
        g.text(u+20,176,label,color,9.7,True)
    ts = [k/500 for k in range(501)]
    g.curve([(x(t), y(sin(t*pi/2)**6)) for t in ts], blue)
    g.curve([(x(t), y((sin(t*pi/2)*(2-3*sin(t*pi/2)**2))**2)) for t in ts], teal, 2, True)
    g.segment(x(0), y(0), x(1), y(0), rust, 2.5)
    g.dot(x(1), y(0), rust)
    g.dot(x(1), y(1), teal)
    g.finish()

    h = Chart("failures.pdf", "Where the local tests can read a rejected coherence", 182)
    h.text(3, 167, "Shared compensation", navy, 11, True)
    h.text(248, 167, "Separate compensation", navy, 11, True)
    words=["00","01","11","10"]
    for start, code in ((0, {"0011","0101","1001","1100"}),
                        (245, {"0011","0110","1001","1100"})):
        h.text(start+6,143,"W / B",grey,9.1,True)
        for i,w in enumerate(words):
            h.text(start+61+47*i,143,w,grey,9.5,True,"center")
            h.text(start+17,122-25*i,w,grey,9.5,True,"center")
            for j,b in enumerate(words):
                s=w+b
                if s in code:
                    fill, text, ink=navy,"active","#FFFFFF"
                elif any(all(s[k]!=q[k] or s[l]!=q[l] for q in code)
                         for k in range(4) for l in range(k)):
                    fill, text, ink="#E3F3EF","tested",teal
                else:
                    fill, text, ink="#FDE7D8","missed",rust
                h.c.setFillColor(HexColor(fill))
                h.c.roundRect(start+39+47*j,114-25*i,44,22,3,fill=1,stroke=0)
                h.text(start+61+47*j,122-25*i,text,ink,9.4,True,"center")
    h.text(3,18,"Rows give the working word W. Columns give the balancing word B.",grey,10)
    h.text(3,4,"A test fixes two digits whose joint values rule out every active word.",grey,10)
    h.finish()


if __name__ == "__main__":
    draw()
