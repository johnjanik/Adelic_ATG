"""Vector figure of the score limits in Adelic ATG, Note 43."""
from pathlib import Path

import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

from correlate import trace_limit, state_limit


def draw():
    for font in ("Vera", "VeraBd"):
        file = Path(reportlab.__file__).parent / "fonts" / (font+".ttf")
        pdfmetrics.registerFont(TTFont(font, str(file)))
    ink, teal, rust, line = "#142D42", "#086D66", "#A34722", "#CFDDDE"
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 183), invariant=1)
    c.setTitle("Sharp upper scores at three by acceptance probability")

    def text(x, y, message, color=ink, size=8.5, bold=False, center=False):
        c.setFillColor(HexColor(color))
        c.setFont("VeraBd" if bold else "Vera", size)
        (c.drawCentredString if center else c.drawString)(x, y, message)

    def rule(x0, y0, x1, y1, color=line, width=.5):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        c.line(x0, y0, x1, y1)

    for pos, label, color in [(52, "Trace", teal), (221, "Arithmetic state at q = 3", rust)]:
        rule(pos, 173, pos+16, 173, color, 1.8)
        text(pos+21, 170, label, color, 8.7, True)
    x0, dx, y0, dy = 32, 405, 33, 306
    for j in range(5):
        y = y0+dy*.1*j
        rule(x0, y, x0+dx, y)
        text(14, y-3, f"{j*.1:g}", center=True)
    for j in range(7):
        x = x0+dx*j/6
        rule(x, y0, x, y0+.4*dy)
        text(x, 17, ("0","1/6","1/3","1/2","2/3","5/6","1")[j], center=True)
    text(233, 2, "Acceptance probability p", center=True)
    points = sorted({j/900 for j in range(901)} | {3**-j for j in range(1, 12)})
    for color, fun in [(teal, trace_limit), (rust, lambda p: state_limit(p, 3))]:
        c.setStrokeColor(HexColor(color))
        c.setFillColor(HexColor(color))
        c.setLineWidth(1.75)
        linepath = c.beginPath()
        for i, p in enumerate(points):
            (linepath.moveTo if i == 0 else linepath.lineTo)(x0+dx*p, y0+dy*fun(p))
        c.drawPath(linepath)
        for p in (1/3, 1/2):
            c.circle(x0+dx*p, y0+dy*fun(p), 2.45, stroke=0, fill=1)
    c.save()


if __name__ == "__main__":
    draw()
