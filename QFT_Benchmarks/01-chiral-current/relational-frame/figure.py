"""Tradeoff between tracking precision and the Bell fidelity guarantee."""
import csv
from pathlib import Path
import reportlab
from reportlab import rl_config
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

for face in ("Vera", "VeraBd"):
    f=Path(reportlab.__file__).parent/"fonts"/(face+".ttf")
    pdfmetrics.registerFont(TTFont(face, str(f)))
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

rl_config.useA85=0
base=Path(__file__).resolve().parent
c=canvas.Canvas(str(base/"tradeoff.pdf"),pagesize=(480,200),invariant=1)
c.setTitle("What survives an increasingly sharp readout?")
ink="#142D42"
teal="#066B64"
red="#9A401B"
gray="#435F72"
line="#CFDDDF"


def label(x,y,s,size=9,color=gray,bold=False,align="center"):
    c.setFont("VeraBd" if bold else "Vera",size)
    c.setFillColor(HexColor(color))
    {"left":c.drawString,"right":c.drawRightString,"center":c.drawCentredString}[align](x,y,s)


def path(xs,ys,color,width=1.6):
    c.setStrokeColor(HexColor(color))
    c.setFillColor(HexColor(color))
    c.setLineWidth(width)
    p=c.beginPath()
    p.moveTo(xs[0],ys[0])
    for x,y in zip(xs[1:],ys[1:]):
        p.lineTo(x,y)
    c.drawPath(p)


with open(base/'readout.csv') as f:
    rows = list(csv.DictReader(f))[:10]


def x(w):
    return 46+26.5*(w-1)


def y(f):
    return 34+(f-.35)*618


label(43,179,'Bell fidelity guaranteed after reading the frame',11,ink,True,'left')
for t in (.35, .40, .45, .5, .55):
    path([44, 421], [y(t)]*2, gray if t == .5 else line, .7)
    label(36, y(t)-3, '%.2f' % t, 8, gray, align='right')
for key, color, caption, offset in (('bell_lo', red, 'One copy', -6),
                                    ('neutral_lo', teal, 'Two copies', 1)):
    xs = [x(int(row['width'])) for row in rows]
    ys = [y(float(row[key])) for row in rows]
    path(xs, ys, color, 1.8)
    for a, b in zip(xs, ys):
        c.circle(a, b, 2.25, fill=1, stroke=0)
    label(425, ys[-1]-2+offset, caption, 8.3, color, True, 'left')
label(425, y(.5)-3, 'Threshold', 8, gray, False, 'left')
for row in rows:
    label(x(int(row['width'])), 20, row['width'], 8, gray)
label(235, 5, 'Packet width at the prime 2 (levels)', 9)
c.showPage()
c.save()
