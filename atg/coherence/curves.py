"""A vector figure of prime transmission bounds in Note 46."""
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
    canvas.setTitle("Marginal transmission certified by a calibrated product")

    def text(x, y, value, color=ink, bold=False, center=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", 8.7)
        (canvas.drawCentredString if center else canvas.drawString)(x, y, value)

    def rule(x, y, r, s, color=line, width=.5):
        canvas.setLineWidth(width)
        canvas.setStrokeColor(HexColor(color))
        canvas.line(x, y, r, s)

    for x, label, color in [(36, "Local upper bound", rust),
                            (175, "Lower bound from product", teal),
                            (345, "Half threshold", ink)]:
        rule(x, 192, x+15, 192, color, 2)
        text(x+21, 189, label, color, True)

    def y(v):
        return 36 + (v-.45)*360

    def x(d):
        return 33 + 28*(d-1)

    def point(d, top):
        upper = 5/8 + 3/(8*(d+1))
        return x(d), y(upper if top else (25/64)/upper)

    area = canvas.beginPath()
    area.moveTo(*point(1, True))
    for d in range(2, 16):
        area.lineTo(*point(d, True))
    for d in reversed(range(1, 16)):
        area.lineTo(*point(d, False))
    area.close()
    canvas.setFillColor(HexColor("#EAF4F2"))
    canvas.drawPath(area, stroke=0, fill=1)

    for v in [.45, .5, .55, .6, .65, .7, .75, .8, .85]:
        rule(x(1), y(v), x(15), y(v), ink if v == .5 else line, 1 if v == .5 else .5)
        text(14, y(v)-3, str(v), ink, v == .5, True)
    for d in range(1, 16):
        text(x(d), 19, str(d), center=True)
    for top, color in [(True, rust), (False, teal)]:
        for d in range(1, 15):
            rule(*point(d, top), *point(d+1, top), color, 1.5)
        for d in range(1, 16):
            canvas.setFillColor(HexColor(color))
            canvas.circle(*point(d, top), 2.6, stroke=0, fill=1)
    text(x(2)-4, y(25/48)+8, "25/48", teal, True, True)
    text(229, 3, "Highest measured exponent at each of the two primes", center=True)
    canvas.save()


if __name__ == "__main__":
    draw()
