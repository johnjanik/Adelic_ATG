"""Vector figure of distances under rational shifts in Adelic ATG, Note 39."""
from pathlib import Path

import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

from transport import distances, ratio


def draw():
    for font in ("Vera", "VeraBd"):
        file = Path(reportlab.__file__).parent / "fonts" / (font+".ttf")
        pdfmetrics.registerFont(TTFont(font, str(file)))
    ink, teal, rust, line = "#142D42", "#086D66", "#A34722", "#CFDDDE"
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 172), invariant=1)
    c.setTitle("Three limits for the same rational shift")

    def text(x, y, message, color=ink, size=8.5, bold=False, center=False):
        c.setFillColor(HexColor(color))
        c.setFont("VeraBd" if bold else "Vera", size)
        (c.drawCentredString if center else c.drawString)(x, y, message)

    def rule(x0, y0, x1, y1, color=line, width=.5):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        c.line(x0, y0, x1, y1)

    for pos, color, name in [(36, ink, "Height"), (153, teal, "Box"),
                             (239, rust, "Signed box")]:
        rule(pos, 163, pos+16, 163, color, 1.65)
        text(pos+21, 160, name, color, 8.6, True)
    x0, dx, y0, dy = 32, 40, 30, 58
    for i in range(5):
        y = y0 + i*dy/2
        rule(x0, y, x0+10*dx, y)
        text(13, y-3, f"{i/2:g}", center=True)
    for j in range(11):
        x = x0+dx*j
        rule(x, y0, x, y0+2*dy)
        text(x, 16, str(2**j), center=True)
    text(232, 2, "Index j of the ratio (9j + 3) / (9j + 2)", center=True)
    data = [distances(ratio(2**j)) for j in range(11)]
    for index, color in enumerate([ink, teal, rust]):
        c.setStrokeColor(HexColor(color))
        c.setFillColor(HexColor(color))
        c.setLineWidth(1.2)
        path = c.beginPath()
        for j, values in enumerate(data):
            x, y = x0+j*dx, y0+values[index]*dy
            (path.moveTo if j == 0 else path.lineTo)(x, y)
            c.circle(x, y, 2, fill=1, stroke=0)
        c.drawPath(path)
    c.save()


if __name__ == "__main__":
    draw()
