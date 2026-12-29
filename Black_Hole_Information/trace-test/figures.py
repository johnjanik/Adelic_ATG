"""Vector figures for the trace detection study. Requires ReportLab."""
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


def draw(rotation, wave, survival, response, thermal):
    install()
    g = Chart('visibility.pdf', 'Full and original position relative entropy at q = 2', 150)
    rows = [row for row in rotation if row[0] == 2]

    def x(n):
        return 37+230*log10(n)/log10(rows[-1][1])

    def y(val):
        return 32+87*val/.25
    g.text(2, 136, 'Relative entropy in nats', navy, 11, True)
    for t in (0., .1, .2, .25):
        g.segment(x(1), y(t), x(rows[-1][1]), y(t))
        g.text(30, y(t)-3, f'{t:g}', grey, 9, align='right')
    for row in rows[::2]:
        g.text(x(row[1]), 18, f'{row[1]:,}', grey, 9, align='center')
    g.text(149, 3, 'Independent copies', navy, 10, True, 'center')
    for j, col in ((2, teal), (3, rust)):
        pts = [(x(row[1]), y(row[j])) for row in rows]
        g.curve(pts, col)
        for pt in pts:
            g.dot(*pt, col)
    g.text(288, 111, 'Full state', teal, 11, True)
    g.text(288, 95, 'Approaches (log 2)/3 nats.', grey, 10)
    g.text(288, 49, 'All position outcomes', rust, 11, True)
    g.text(288, 33, 'Falls as 1/(4n) nats.', grey, 10)
    g.finish()

    g = Chart('packet.pdf', 'Energy of one broadening packet', 139)
    g.text(3, 125, 'Energy divided by its value at scale one', navy, 11, True)
    x = lambda r: 34+216*log10(r)/log10(1024)
    y = lambda t: 33+75*t
    for t in (0., .5, 1.):
        g.segment(x(1), y(t), x(1024), y(t))
        g.text(25, y(t)-3, f'{t:g}', grey, 9, align='right')
    for r in (1, 4, 16, 64, 256, 1024):
        g.text(x(r), 19, f'{r:g}', grey, 9, align='center')
    g.text(135, 3, 'Wavelength scale R', navy, 10, True, 'center')
    for j, col in ((1, teal), (5, rust)):
        pts = [(x(row[0]), y(row[j]/wave[0][j])) for row in wave if row[0] <= 1024]
        g.curve(pts, col)
        for pt in pts:
            g.dot(*pt, col)
    g.text(273, 105, 'Modular cost at the fixed cut', teal, 11, True)
    g.text(273, 87, 'Distance from the cut offsets the', grey, 10)
    g.text(273, 74, 'falling translation energy.', grey, 10)
    g.text(273, 44, 'Translation energy', rust, 11, True)
    g.text(273, 27, 'Both null energies fall as 1/R.', grey, 10)
    g.finish()

    g = Chart('prime.pdf', 'Slow response of a fixed modulo-three test', 158)
    g.segment(241, 3, 241, 154)
    for side in (0, 1):
        step = side*242
        g.text(step+2, 143, ['Rescaled survival weight', 'Cost for a unit response'][side],
               navy, 11, True)
        if side == 0:
            x = lambda p: 36+180*(log10(p)-1)/(log10(survival[-1][0])-1)
            y = lambda t: 34+89*(t-.5)/.3
            grid = (.5, .6, .7, .8)
            pts = [(x(p), y(t)) for p, _, t, _, _ in survival if p >= 11]
            ticks = [(10, '10'), (1000, '1,000'), (1e5, '100,000'), (2e6, '2M')]
            title, col = 'Prime cutoff', teal
        else:
            x = lambda L: step+39+177*(log10(L)-log10(8))/(5-log10(8))
            y = lambda c: 34+89*(log10(c)+3)/3.5
            grid = (.001, .01, .1, 1.)
            pts = [(x(r[0]), y(r[-1])) for r in response]
            ticks = [(10, '10'), (100, '100'), (1e3, '1,000'), (1e4, '10k'), (1e5, '100k')]
            title, col = 'Log scale L = log(1/t)', rust
        for t in grid:
            g.segment(step+36, y(t), step+217, y(t))
            g.text(step+30, y(t)-3, f'{t:g}', grey, 9, align='right')
        for place, label in ticks:
            g.text(x(place), 20, label, grey, 8.5, align='center')
        g.curve(pts, col)
        g.dot(*pts[-1], col)
        g.text(step+122, 4, title, navy, 10, True, 'center')
    g.finish()

    g = Chart('heat.pdf', 'Order of limits in the heat readout', 143)
    g.text(3, 129, 'Response to a unit change at the lowest heights', navy, 11, True)
    x = lambda y: 29+240*(log10(y)+3)/(log10(50)+3)
    y = lambda v: 35+79*v/1.35
    for t in (0., .5, 1., 1.25):
        g.segment(x(.001), y(t), x(50), y(t))
        g.text(x(.001)-6, y(t)-3, f'{t:g}', grey, 9, align='right')
    for t in (.001, .01, .1, 1., 10., 50.):
        g.text(x(t), 20, f'{t:g}', grey, 9, align='center')
    g.text(148, 4, 'Heat time times squared height cutoff', navy, 10, True, 'center')
    for z, col, pos in ((1., blue, 95), (100., teal, 70), (0., rust, 45)):
        g.curve([(x(a), y(b)) for k, a, b in thermal if k == z], col)
        g.segment(295, pos+3, 314, pos+3, col, 2.1)
        g.text(320, pos, f'Heat time times b = {z:g}', col, 10, True)
    g.finish()
