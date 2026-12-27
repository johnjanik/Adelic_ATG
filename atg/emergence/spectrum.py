"""Vector figure of normalized forward amplitudes in Adelic ATG, Note 38."""
from pathlib import Path

import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

from emergence import K, continuous, relative


def draw():
    for font in ("Vera", "VeraBd"):
        file = Path(reportlab.__file__).parent / "fonts" / (font+".ttf")
        pdfmetrics.registerFont(TTFont(font, str(file)))
    ink, teal, rust, line = "#142D42", "#086D66", "#A34722", "#CFDDDE"
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 163), invariant=1)
    c.setTitle("Recurrence in the log frequency band")

    def text(x, y, message, color=ink, size=8.5, bold=False, center=False):
        c.setFillColor(HexColor(color))
        c.setFont("VeraBd" if bold else "Vera", size)
        (c.drawCentredString if center else c.drawString)(x, y, message)

    def rule(x0, y0, x1, y1, color=line, width=.5):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        c.line(x0, y0, x1, y1)

    text(1, 148, "Normalized magnitude", ink, 9.6, True)
    for pos, color, name in [(153, rust, "L = 3"), (229, teal, "L = 48"),
                             (316, ink, "Continuum")]:
        rule(pos, 151, pos+16, 151, color, 1.65)
        text(pos+21, 148, name, color, 8.5, True)
    for i in range(5):
        y = 32 + i*26
        rule(30, y, 446, y)
        text(12, y-3, f"{i/4:g}", center=True)
    for z in range(0, 25, 2):
        x = 30+416*z/24
        rule(x, 32, x, 136)
        text(x, 18, str(z), center=True)
    text(238, 3, "Modular time in units of 1/K", center=True)
    for limit, color in [(3, rust), (48, teal), (None, ink)]:
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(1.35 if limit is None else 1.05)
        path = c.beginPath()
        for j in range(1201):
            z = 24*j/1200
            ratio = abs(continuous(z))/K if limit is None else relative(limit, z)
            (path.moveTo if j == 0 else path.lineTo)(30+416*j/1200, 32+104*ratio)
        c.drawPath(path)
    c.save()


if __name__ == "__main__":
    draw()
