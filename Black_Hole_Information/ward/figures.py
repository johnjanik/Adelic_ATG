"""Vector figures for the modular Ward study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log10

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
        self.c=Canvas(file,pagesize=(480,height),initialFontName="Regular")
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


def draw(bands, curves, moments):
    install()
    g = Chart('lifts.pdf', 'Two extensions of the same flow on a null surface', 163)
    g.segment(239, 4, 239, 158)
    for offset, top, title, label, col in [
        (0, 79, 'Opposite rescalings', 'Volume unchanged', teal),
        (241, 121, 'Tangent dilation alone', 'Volume doubles', rust)]:
        x, y = offset+32, 37
        g.text(offset+8, 146, title, navy, 11, True)
        g.segment(x-10, y, x+189, y, grey)
        g.segment(x, y-6, x, 130, grey)
        g.text(x-13, 126, 'w', grey, 10)
        g.text(x+188, y-12, 'v', grey, 10)
        g.c.setFillColor(HexColor(col))
        g.c.setFillAlpha(.09)
        g.c.rect(x, y, 160, top-y, fill=1, stroke=0)
        g.c.setFillAlpha(1)
        g.curve([(x, y), (x, top), (x+160, top), (x+160, y)], col, 1.7)
        g.curve([(x, y), (x, 121), (x+80, 121), (x+80, y)], grey, 1.2, True)
        g.segment(x, y, x+160, y, blue, 2.5)
        g.dot(x+80, y, blue)
        g.dot(x+160, y, blue)
        g.text(x+78, y-13, '1', blue, 9, True)
        g.text(x+158, y-13, '2', blue, 9, True)
        g.text(x-6, 118, '1', grey, 9, align='right')
        if not offset:
            g.text(x-6, 76, '0.5', teal, 9, align='right')
        g.text(x+80, 5, label, col, 10, True, 'center')
    g.finish()

    g = Chart('cost.pdf', 'Probability transferred by a phase and cost of a larger transfer', 175)
    g.segment(238, 5, 238, 171)
    g.text(3, 158, 'Largest transfer by a phase', navy, 11, True)
    g.text(250, 158, 'Least relative entropy in nats', navy, 11, True)
    for left in (0, 243):
        def x(t):
            return left+33+179*t

        def y(t):
            return 35+108*t

        for t in (0., .25, .5, .75, 1.):
            g.segment(x(0), y(t), x(1), y(t))
            val = 5*t if left else t
            g.text(x(0)-6, y(t)-3, f'{val:g}', grey, 9, align='right')
        base = log10(200/5)

        def scale(p):
            return log10(p/5)/base

        if not left:
            g.curve([(x(scale(p)), y(cap)) for p, _, _, _, _, cap, _ in bands], teal)
            for p in (5, 11, 31, 101, 199):
                pt = next(b for b in bands if b[0] == p)
                g.dot(x(scale(p)), y(pt[5]), teal)
                g.text(x(scale(p)), 21, str(p), grey, 9, align='center')
            g.text(120, 4, 'Prime', navy, 10, True, 'center')
        else:
            for t in (0., .25, .5, .75, 1.):
                g.text(x(t), 21, f'{t:g}', grey, 9, align='center')
            for p, col in [(199, rust), (31, blue), (11, teal)]:
                g.curve([(x(t), y(d/5)) for k, t, _, d in curves if k == p], col)
                g.text(x(1)+5, y(next(d/5 for k, t, _, d in curves if p == k and t == 1))-2.8,
                       str(p), col, 8, True)
            g.text(366, 4, 'Transferred probability', navy, 10, True, 'center')
    g.finish()

    g = Chart('moments.pdf', 'Mean energy and excited probability of the same packet', 121)
    g.text(3, 106, 'First moment of the squared momentum', navy, 11, True)
    g.segment(258, 3, 258, 115)
    def x(n):
        return 24+185*log10(n/2)/log10(256)

    def y(t):
        return 26+64*t
    for t in (0, .5, 1):
        g.segment(x(2), y(t), x(512), y(t))
        g.text(x(2)-5, y(t)-3, f'{t:g}', grey, 9, align='right')
    for n in (2, 8, 32, 128, 512):
        g.text(x(n), 12, str(n), grey, 9, align='center')
    g.text(225, 12, 'N', grey, 9, True)
    for j, col in ((2, teal), (4, rust)):
        pts = [(x(row[1]), y(row[j])) for row in moments if row[0] == 2]
        g.curve(pts, col)
        for pt in pts:
            g.dot(*pt, col)
    g.text(276, 90, 'Mean approaches one', teal, 11, True)
    g.text(276, 72, 'At N = 512 the mean is 0.999999.', grey, 10)
    g.text(276, 43, 'Excited weight approaches zero', rust, 11, True)
    g.text(276, 25, 'About 3 parts per million remain.', grey, 10)
    g.finish()
