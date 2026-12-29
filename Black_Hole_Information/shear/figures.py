"""Vector figures for the modular shear study. Requires ReportLab."""
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import log10, pi, cos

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



def draw(rotations, spectra):
    install()
    g = Chart('orbit.pdf', 'Occupation and entanglement on the optimal orbit', 150)
    g.text(2, 135, 'Occupation cost  e', navy, 11, True)
    g.text(248, 135, 'Two-qubit negativity', navy, 11, True)
    g.segment(239, 5, 239, 145)
    for left, scale in [(0, .34), (245, .21)]:
        def x(t):
            return left+34+176*t
        def y(t):
            return 30+77*t/scale
        for t in ([0, .1, .2, .3] if not left else [0, .05, .1, .15, .2]):
            g.segment(x(0), y(t), x(1), y(t))
            g.text(x(0)-6, y(t)-3, f'{t:g}', align='right', size=9)
        for t in [0, .25, .5, .75, 1]:
            g.text(x(t), 16, f'{t:g}', size=9, align='center')
        for j, (q, color) in enumerate([(2, navy), (3, teal), (5, rust)]):
            g.segment(left+19+69*j, 119, left+33+69*j, 119, color, 2.4)
            g.text(left+38+69*j, 116, f'q = {q}', color, 9.2, True)
            points = [(x(r[2]), y(r[7] if left else r[4])) for r in rotations if r[0]==q]
            g.curve(points, color, 1.9)
            g.dot(*points[-1], color)
        g.text(x(.5), 2, 'Fraction of maximum coherence', navy, 9.4, True, 'center')
    g.finish()

    g = Chart('signs.pdf', 'Sign of the response to unit stresses', 142)
    g.text(4, 128, 'Two unit stresses at a relative angle', navy, 11, True)
    def x(t):
        return 32+251*t/90
    def y(t):
        return 74+39*t
    for t in [-1., -.5, 0., .5, 1.]:
        g.segment(x(0), y(t), x(90), y(t), grey if t==0 else grid)
        g.text(x(0)-6, y(t)-3, f'{t:g}', align='right', size=9)
    for t in range(0, 91, 15):
        g.text(x(t), 19, str(t), align='center', size=9)
    g.text(x(45), 4, 'Angle in degrees', navy, 9.6, True, 'center')
    for j, (a, color, label) in enumerate([(0., blue, 'Pure scalar'),
                                            (.5, teal, 'Equal mixture'),
                                            (1., rust, 'Pure tensor')]):
        points = [(x(t/2), y(1-a+a*cos(pi*t/180))) for t in range(181)]
        g.curve(points, color)
        g.dot(*points[-1], color)
        g.text(297, y(1-2*a)-3, label, color, 10, True)
        g.text(471, y(1-2*a)-3, ['+1', '0', '-1'][j], color, 10, True, 'right')
    g.text(471, 128, 'Residue in static units', grey, 9, False, 'right')
    g.finish()

    g = Chart('poles.pdf', 'A threshold for two massless modes', 158)
    g.text(2, 143, 'Scaled resolvent of a unit shear source', navy, 11, True)
    def xx(z):
        return 34+28.5*(8+log10(z))
    def yy(a):
        return 32+92*a
    for val in (0., .25, .5, .75, 1.):
        g.segment(xx(1.e-8), yy(val), xx(1), yy(val))
        g.text(28, yy(val)-3, f'{val:g}', size=9, align='right')
    for j in range(-8, 1, 2):
        g.text(xx(10.**j), 18, '1' if j==0 else f'1e{j}', size=9, align='center')
    g.text(xx(.0001), 3, 'Positive spectral parameter z', navy, 9.6, True, 'center')
    g.text(471, 143, 'Pole strength as z tends to zero', grey, 9, align='right')
    for j, (k, frac, color, label, value) in enumerate([
            (2, 1., blue, 'Critical, k = 2', '15/16'),
            (1, 1., teal, 'Critical, k = 1', '3/4'),
            (1, .95, rust, '95% of critical, k = 1', '0'),
            (1, 0., grey, 'Free pair, k = 1', '0')]):
        pts = [(xx(z), yy(r)) for a, b, z, r in spectra if a==k and b==frac]
        g.curve(pts, color, 2., j==3)
        v = 116-24*j
        g.segment(278, v, 293, v, color, 2.4)
        g.text(298, v-3, label, color, 9.8, True)
        g.text(471, v-3, value, color, 9.8, True, 'right')
    g.text(278, 18, 'Both shear channels have these residues.', grey, 9.)
    g.finish()
