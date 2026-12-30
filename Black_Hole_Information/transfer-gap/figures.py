"""Vector figures for the spectral and transfer study. Requires ReportLab."""
import numpy as np
from pathlib import Path
from math import log10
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



def rectangle():
    g = Chart('rectangle.pdf', 'The two swaps in a partner branch', 146)
    g.text(5,130,'The same first hit, four compatible words',navy,12,True)
    for y,lab,color in [(88,'Pair 01',teal),(29,'Pair 10',rust)]:
        g.text(6,y-3,lab,color,11,True)
        g.segment(123,y,385,y,grey,1.1)
    for x,name in ((135,'Spectators B'),(366,'Spectators C')):
        g.text(x,111,name,grey,10,True,'center')
        g.segment(x,29,x,88,grey,1.1)
    g.curve([(135,88),(366,29)],'#8798AE',1,True)
    g.curve([(135,29),(366,88)],'#8798AE',1,True)
    for x,y,word,v in [(135,88,'01   0011','+'),(366,88,'01   0101','-'),
                       (135,29,'10   0011','-'),(366,29,'10   0101','+')]:
        g.c.setFillColor(HexColor(teal if y==88 else rust))
        g.c.roundRect(x-50,y-11,100,22,4,fill=1,stroke=0)
        g.text(x,y-4,v+'     '+word,'#FFFFFF',11,True,'center')
    g.text(475,2,'Signs of the test vector',grey,9,False,'right')
    g.finish()


def gridplot(g, title, xs, ys, tags, left=38, height=141):
    g.text(3,height+74,title,navy,12,True)
    for x,v in xs:
        g.segment(x,36,x,36+height)
        g.text(x,20,v,grey,9,False,'center')
    for y,v in ys:
        g.segment(left,y,461,y)
        g.text(left-7,y-3,v,grey,9,False,'right')
    for x,col,txt in tags:
        g.segment(x,height+54,x+15,height+54,col,2)
        g.text(x+20,height+51,txt,col,9,True)
    g.text(246,3,'Input coherence x',navy,10,True,'center')


def crossing():
    from resonance import F, S, x, q
    import sympy as sp
    g = Chart('crossing.pdf', 'Two settings giving exact octonion derivations', 231)
    def X(z):
        return 38+423*z
    def Y(z):
        return 36+141*z
    gridplot(g, 'Return probability q for zero frequency mismatch',
             [(X(t/5), f'{t/5:g}') for t in range(6)],
             [(Y(t/4),f'{t/4:g}') for t in range(5)],
             [(14,teal,'Original directions'),(158,rust,'Two reversed planes'),(317,blue,'Equal probabilities')])
    def root(func, z):
        lo, hi = 0., 1.
        assert func(z,lo) <= 1.e-8 and func(z,hi) >= -1.e-8
        for _ in range(48):
            mid = (lo+hi)/2
            if func(z,mid)>0:
                hi = mid
            else:
                lo = mid
        return (lo+hi)/2
    for eq, start, col in [(F,0,teal),(sp.cancel(S/(x*(1-x)**2*(1+x))),.852872652974,rust)]:
        fun = sp.lambdify((x,q),eq)
        g.curve([(X(z),Y(root(fun,z))) for z in np.linspace(start,1,600,endpoint=False)]+[(461,Y(1))],col)
    g.curve([(38,Y(.25)),(461,Y(.25))],blue,1.35,True)
    g.dot(X(.2),Y(.445489562),teal)
    g.text(55,119,'q = 0.44549',teal,10,True)
    g.dot(X(.933984689),Y(.25),rust)
    g.finish()


def orders():
    g = Chart('orders.pdf','Quadratic and cubic frequency corrections',231)
    def X(z):
        return 38+423*(log10(z)+4)/3
    def Y(z):
        return 36+141*(log10(z)+4)/5
    gridplot(g,'Distance to the nearest derivation, divided by x squared',
             [(X(t),f'{t:g}') for t in [1.e-4,.001,.01,.1]],
             [(Y(t),f'{t:g}') for t in [.0001,.001,.01,.1,1.,10.]],
             [(15,navy,'Input'),(100,teal,'Equal probabilities'),(278,rust,'With hit phase flip')])
    from information import at, distances
    import sympy as sp
    for b,t,c in [(1,1,navy),(sp.Rational(1,4),1,teal),(sp.Rational(1,4),-1,rust)]:
        dots = []
        for v in np.geomspace(.0001,.1,85):
            a = sp.Rational(str(float(v)))
            w,_ = at(a,sp.Integer(1) if b==1 else b,t)
            dots.append((X(v),Y(float(distances(w)/a**2))))
        g.curve(dots,c)
    g.finish()


if __name__=='__main__':
    install()
    rectangle()
    crossing()
    orders()
