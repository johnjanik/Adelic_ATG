"""Plot the finite band and the single-mark distances in Eq. (22)."""
from math import sqrt, log, exp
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
                    pagesize=(454, 189), invariant=1)
    canvas.setTitle("A fixed mark and the growing band")

    def text(x, y, value, color=ink, bold=False, center=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", 8.7)
        (canvas.drawCentredString if center else canvas.drawString)(x, y, value)

    def rule(x, y, r, s, color=line, width=.5):
        canvas.setLineWidth(width)
        canvas.setStrokeColor(HexColor(color))
        canvas.line(x, y, r, s)

    for x, label, color in [(50, "Fixed mark at three", rust),
                            (235, "Normalized band", teal)]:
        rule(x, 180, x+17, 180, color, 2)
        text(x+22, 177, label, color, True)
    x0, width, y0, scale = 30, 403, 33, 80
    for k in range(7):
        y = y0 + k * scale/4
        rule(x0, y, x0+width, y)
        text(13, y-3, f"{k/4:g}", center=True)
    rule(x0, y0 + 1.5*scale, x0+width, y0+1.5*scale, rust, 1.8)
    for j in range(1, 8):
        x = x0 + width*(j-1)/6
        text(x, 17, f"{3**j:,}", center=True)
    text(230, 1, "Number of labels in the band (logarithmic scale)", center=True)
    canvas.setStrokeColor(HexColor(teal))
    canvas.setLineWidth(1.8)
    path = canvas.beginPath()
    for i in range(601):
        d = exp(log(3)*(1+i/100))
        (path.lineTo if i else path.moveTo)(x0 + width*i/600, y0 + 1.5*scale/sqrt(d))
    canvas.drawPath(path)
    canvas.setFillColor(HexColor(teal))
    for j in range(1, 8):
        x, y = x0 + width*(j-1)/6, y0 + 1.5*scale/sqrt(3**j)
        canvas.circle(x, y, 2.6, stroke=0, fill=1)
        if j in (4, 6):
            text(x, y+9, "1/6" if j == 4 else "1/18", teal, True, True)
    canvas.save()


if __name__ == "__main__":
    draw()
