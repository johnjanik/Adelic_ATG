"""Vector figure of the two-prime arithmetic heat experiment in Adelic ATG, Note 40."""
from pathlib import Path

import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

from marking import evaluate


def draw():
    for font in ("Vera", "VeraBd"):
        file = Path(reportlab.__file__).parent / "fonts" / (font+".ttf")
        pdfmetrics.registerFont(TTFont(font, str(file)))
    ink, teal, rust, line = "#142D42", "#086D66", "#A34722", "#CFDDDE"
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 164), invariant=1)
    c.setTitle("One profile translated by two arithmetic ratios")

    def text(x, y, message, color=ink, size=8.5, bold=False, center=False):
        c.setFillColor(HexColor(color))
        c.setFont("VeraBd" if bold else "Vera", size)
        (c.drawCentredString if center else c.drawString)(x, y, message)

    def rule(x0, y0, x1, y1, color=line, width=.5):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        c.line(x0, y0, x1, y1)

    for pos, color, name in [(34, ink, "Shift 3/2"), (149, teal, "Shift 243/256")]:
        rule(pos, 155, pos+16, 155, color, 1.65)
        text(pos+21, 152, name, color, 8.6, True)
    c.setDash(3, 2)
    rule(307, 155, 326, 155, rust, 1.3)
    c.setDash()
    text(332, 152, "Respective limits", rust, 8.6, True)
    x0, dx, y0, dy = 32, 40, 30, 105
    for i in range(5):
        y = y0 + i*dy/4
        rule(x0, y, x0+10*dx, y)
        text(13, y-3, f"{i/4:g}", center=True)
    for i in range(11):
        x = x0+dx*i
        rule(x, y0, x, y0+dy)
        text(x, 16, str(2**i), center=True)
    text(232, 2, "Averaging scale s", center=True)
    for u, v, color in [(-1, 1, ink), (-8, 5, teal)]:
        data = [evaluate(2**i, u, v) for i in range(11)]
        y = y0+data[0][3]*dy
        c.setDash(3, 2)
        rule(x0, y, x0+10*dx, y, rust, .9)
        c.setDash()
        c.setStrokeColor(HexColor(color))
        c.setFillColor(HexColor(color))
        c.setLineWidth(1.25)
        path = c.beginPath()
        for j, values in enumerate(data):
            x, y = x0+j*dx, y0+values[1]*dy
            (path.moveTo if j == 0 else path.lineTo)(x, y)
            c.circle(x, y, 1.8, fill=1, stroke=0)
        c.drawPath(path)
    c.save()


if __name__ == "__main__":
    draw()
