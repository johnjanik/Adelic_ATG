"""Vector figures for the balancing record study. Requires ReportLab."""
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
    g=Chart("exchange.pdf","Two balancing rules for the same four-stage path",212)
    xs=[51,177,303,429]
    g.text(0,197,"Working position",navy,11,True)
    g.text(480,197,"Each path has total upper count two",grey,10,False,"right")
    for x,w in zip(xs,("00","01","10","11")):
        g.text(x,174,w,navy,14,True,"center")
    for y,col,title,words in [(111,teal,"Both middle positions use the same balancing word",("11","01","01","00")),
                              (28,rust,"The middle positions use different balancing words",("11","10","01","00"))]:
        g.text(0,y+29,title,col,11,True)
        for j,(x,w) in enumerate(zip(xs,words)):
            if j<3:
                g.segment(x+34,y,xs[j+1]-34,y,grey,1.1)
                for u,v in ((x+34,4),(xs[j+1]-34,-4)):
                    for h in (-3,3):
                        g.segment(u,y,u+v,y+h,grey,1.1)
            g.c.setFillColor(HexColor(col if j in (1,2) else "#E9EFF2"))
            g.c.roundRect(x-30,y-13,60,26,5,fill=1,stroke=0)
            g.text(x,y-5,w,"#FFFFFF" if j in (1,2) else navy,14,True,"center")
    g.finish()

    f=Chart("visibility.pdf","Optimal detection and retained coherence",188)
    x=lambda t:38+407*t
    y=lambda a:39+112*a
    f.text(38,172,"Best probability of identifying the timing alternative",navy,11,True)
    for i in range(6):
        v=i/5
        f.segment(x(v),y(0),x(v),y(1))
        f.segment(x(0),y(v),x(1),y(v))
        f.text(x(v),23,f"{v:g}",grey,10,align="center")
        f.text(31,y(v)-3,f"{.5+.5*v:g}",grey,10,align="right")
    f.text(x(.5),4,"Fraction of working coherence retained",navy,10.5,True,"center")
    f.curve([(x(i/1000),y((1-(i/1000)**2)**.5)) for i in range(1001)],teal)
    for t,v in [(0,1),(.8,.6),(1,0)]:
        f.dot(x(t),y(v),rust)
    f.text(x(.8)-10,y(.6)-4,"80% coherence, 80% success",rust,10,True,"right")
    f.finish()


if __name__=="__main__":
    draw()
