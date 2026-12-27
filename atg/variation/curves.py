"""Vector figure of the two-prime variation experiment in Adelic ATG, Note 41."""
from pathlib import Path

import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

from variation import variation, limits, A3


def draw():
    for font in ("Vera", "VeraBd"):
        file = Path(reportlab.__file__).parent / "fonts" / (font+".ttf")
        pdfmetrics.registerFont(TTFont(font, str(file)))
    ink, teal, rust, line = "#142D42", "#086D66", "#A34722", "#CFDDDE"
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 164), invariant=1)
    c.setTitle("One energy distribution and three different phase conventions")

    def text(x, y, message, color=ink, size=8.5, bold=False, center=False):
        c.setFillColor(HexColor(color))
        c.setFont("VeraBd" if bold else "Vera", size)
        (c.drawCentredString if center else c.drawString)(x, y, message)

    def rule(x0, y0, x1, y1, color=line, width=.5):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        c.line(x0, y0, x1, y1)

    series = [("Positive", teal, "positive", 0.), ("Threshold", rust, "threshold", limits()["variation"]),
              ("Parity", ink, "parity", 8*A3)]
    for pos, (name, color, _, _) in zip((54, 194, 340), series):
        rule(pos, 155, pos+16, 155, color, 1.65)
        text(pos+21, 152, name, color, 8.6, True)
    x0, dx, y0, dy = 32, 65, 33, 145
    for i in range(4):
        y = y0+dy*.2*i
        rule(x0, y, x0+dx*6, y)
        text(13, y-3, f"{i*.2:g}", center=True)
    values = [variation(4**j) for j in range(1, 8)]
    for i in range(7):
        x = x0+dx*i
        rule(x, y0, x, y0+.7*dy)
        text(x, 17, str(4**(i+1)), center=True)
    text(230, 2, "Averaging scale s", center=True)
    for name, color, key, limit in series:
        c.setDash(2, 2)
        rule(x0, y0+dy*limit, x0+dx*6, y0+dy*limit, color, .8)
        c.setDash()
        c.setStrokeColor(HexColor(color))
        c.setFillColor(HexColor(color))
        c.setLineWidth(1.35)
        path = c.beginPath()
        for j, result in enumerate(values):
            x, y = x0+j*dx, y0+result[key]*dy
            (path.moveTo if j == 0 else path.lineTo)(x, y)
            c.circle(x, y, 1.75, fill=1, stroke=0)
        c.drawPath(path)
    c.save()


if __name__ == "__main__":
    draw()
