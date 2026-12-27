"""A vector figure of the squared deviations in Note 45, Eq. (22)."""
from math import log, exp
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    for font in ("Vera", "VeraBd"):
        path = Path(reportlab.__file__).parent / "fonts" / (font + ".ttf")
        pdfmetrics.registerFont(TTFont(font, str(path)))
    ink, teal, rust, line = "#142D42", "#086D66", "#A34722", "#CFDDDE"
    canvas = Canvas(str(Path(__file__).with_suffix(".pdf")),
                    pagesize=(454, 201), invariant=1)
    canvas.setTitle("Squared deviations from a quarter of the input vector")

    def text(x, y, value, color=ink, bold=False, center=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", 8.7)
        (canvas.drawCentredString if center else canvas.drawString)(x, y, value)

    def rule(x, y, r, s, color=line, width=.5):
        canvas.setLineWidth(width)
        canvas.setStrokeColor(HexColor(color))
        canvas.line(x, y, r, s)

    for x, label, color in [(46, "Quarter phase average", teal),
                            (241, "Integral projection", rust)]:
        rule(x, 192, x+17, 192, color, 2)
        text(x+22, 189, label, color, True)
    x0, width, y0, scale = 32, 406, 34, 544
    for k in range(6):
        y = y0 + k*scale/20
        rule(x0, y, x0+width, y)
        text(13, y-3, f"{k/20:g}", center=True)

    def xcoord(d):
        return x0 + width*log(d/9)/log(3**8)

    for j in range(2, 11, 2):
        x = xcoord(3**j)
        text(x, 18, f"{3**j:,}", center=True)
    text(232, 1, "Number of labels (logarithmic scale)", center=True)
    for color, curve in [(teal, lambda d: 9/(16*d)),
                         (rust, lambda d: 3/16 + 3/(8*d))]:
        canvas.setStrokeColor(HexColor(color))
        canvas.setLineWidth(1.75)
        path = canvas.beginPath()
        for i in range(401):
            d = exp(log(3)*(2+i/50))
            (path.lineTo if i else path.moveTo)(xcoord(d), y0 + scale*curve(d))
        canvas.drawPath(path)
        canvas.setFillColor(HexColor(color))
        for j in range(2, 11, 2):
            d = 3**j
            x, y = xcoord(d), y0 + scale*curve(d)
            canvas.circle(x, y, 2.7, stroke=0, fill=1)
            if j == 4:
                label = "1/144" if color == teal else "83/432"
                text(x, y+10, label, color, True, True)
    text(311, 117, "Limit of projection = 3/16", rust)
    canvas.save()


if __name__ == "__main__":
    draw()
