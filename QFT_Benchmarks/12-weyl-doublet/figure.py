"""Reproduce the three schematic and numerical panels in the study."""
import csv
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from math import pi
import reportlab
from pathlib import Path
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(Path(reportlab.__file__).parent/"fonts"/(face+".ttf"))))

ink, teal, rust, slate, line, mist = "#142D42", "#066B64", "#A2441E", "#45607C", "#CEDCD9", "#E7F4EF"
W = 550


def start(name, h):
    global c
    c = canvas.Canvas(name+".pdf", pagesize=(W, h), invariant=1)
    c.setTitle(name.capitalize())
    c.setLineCap(1)


def text(x, y, label, size=11, colour=ink, anchor="center", bold=False):
    c.setFillColor(HexColor(colour))
    c.setFont("VeraBd" if bold else "Vera", size)
    {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[anchor](x, y, label)


def edge(x, y, u, v, color=line, width=1):
    c.setLineWidth(width)
    c.setStrokeColor(HexColor(color))
    c.line(x, y, u, v)


def dot(x, y, r, color):
    c.setFillColor(HexColor(color))
    c.circle(x, y, r, fill=1, stroke=0)


def record(x, y, name, color=ink):
    dot(x, y, 15, color)
    text(x, y-4, name, 11, "#FFFFFF", bold=True)


def routes():
    start("paths", 165)
    text(12, 148, "Four contacts share B and C", 12, ink, "left", True)
    text(535, 148, "The fifth changes B", 12, ink, "right", True)
    edge(260, 133, 260, 20, line)
    for i in range(4):
        x = 36+i*54
        clr = teal if i < 3 else rust
        for xx in (61, 173):
            edge(x, 103, xx, 43, clr, 1.7)
        record(x, 108, "I"+str(i), clr)
    record(61, 41, "C")
    record(173, 41, "B")
    text(61, 10, "window", 10, ink)
    text(173, 10, "full", 10, ink)
    for x, name in [(339, "D1"), (473, "D2")]:
        edge(x, 107, 406, 41, slate, 2)
        record(x, 108, name, slate)
    record(406, 41, "B")
    text(406, 10, "shared phase", 10, ink)
    c.save()


def read(name):
    with open(name+".csv") as file:
        return [[float(x) for x in row] for row in list(csv.reader(file))[1:]]


def threshold():
    data = read("threshold")
    start("transition", 210)
    x = lambda a: 63+(.12+a)*1950
    y = lambda b: 34+(b+.00125)*26000
    for j in range(-1, 5):
        edge(63, y(j*.001), 531, y(j*.001), line if j else ink, .6 if j else 1.25)
        text(51, y(j*.001)-3, str(j), 10, slate, "right")
    for a in [-.12, -.08, -.04, 0, .04, .08, .12]:
        text(x(a), 15, str(a), 10, slate)
    text(298, 3, "Signed detuning z", 10, ink)
    text(12, 194, "Polarization × 1,000", 11, ink, "left", True)
    for i, (clr, label) in enumerate([(slate, "s = 139.8"), (rust, "Threshold"), (teal, "s = 140")]):
        X = 188+119*i
        edge(X, 198, X+17, 198, clr, 2.2)
        text(X+24, 194, label, 11, clr, "left", True)
        for p, q in zip(data, data[1:]):
            edge(x(p[0]), y(p[i+1]), x(q[0]), y(q[i+1]), clr, 2)
    for a in [-.06725238, .06725238]:
        dot(x(a), y(0), 4, teal)
    dot(x(0), y(0), 4, rust)
    c.save()


def nodes():
    start("degrees", 159)
    text(10, 142, "Transverse charge on a finite section", 12, ink, "left", True)
    for x, col, tag in [(367, teal, "+1"), (447, rust, "-1")]:
        dot(x, 146, 7, col)
        text(x+13, 142, tag, 11, col, "left", True)
    x = lambda u: 96+420*(u+pi/2)/(2*pi)
    for j in (0, 1, 2, 3, 4):
        u = (j-1)*pi/2
        edge(x(u), 43, x(u), 123)
        text(x(u), 24, ("-1.57", "0", "1.57", "3.14", "4.71")[j], 10, slate)
    for pair in (1, -1):
        y = 81+19*pair
        edge(96, y, 516, y, slate)
        text(77, y-4, "Pair "+("A" if pair == 1 else "B"), 11, ink, "right", True)
    for pair, z, u, det, sign, *_ in read("nodes"):
        y = 81+19*pair
        dot(x(u), y, 9, teal if sign > 0 else rust)
        text(x(u), y-4, "+" if sign > 0 else "-", 14, "#FFFFFF", bold=True)
    text(306, 6, "Centred angle at three  (radians)", 10, ink)
    c.save()


if __name__ == "__main__":
    routes()
    threshold()
    nodes()
