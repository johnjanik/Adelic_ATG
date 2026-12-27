"""Plot the off-diagonal heat coefficient in Note 37 with ReportLab."""
from math import exp, expm1
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    for font in ("Vera", "VeraBd"):
        name = Path(reportlab.__file__).parent / "fonts" / (font+".ttf")
        pdfmetrics.registerFont(TTFont(font, str(name)))
    ink, teal, rust, line = "#142D42", "#086D66", "#9B431F", "#D2DFDF"
    canvas = Canvas(str(Path(__file__).with_suffix(".pdf")),
                    pagesize=(454, 116), invariant=1)
    canvas.setTitle("Short-time size of the off-diagonal heat coefficient")

    def label(x, y, text, color=ink, size=8.4, bold=False, center=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", size)
        (canvas.drawCentredString if center else canvas.drawString)(x, y, text)

    def rule(x0, y0, x1, y1, color=line, width=.6):
        canvas.setLineWidth(width)
        canvas.setStrokeColor(HexColor(color))
        canvas.line(x0, y0, x1, y1)

    label(1, 103, "Off-diagonal size divided by t", teal, 9.4, True)
    x0, dx, y0 = 32, 26, 18
    for power, name in [(-1, "0.5"), (0, "1"), (1, "2"), (2, "4"),
                        (3, "8"), (4, "16"), (5, "32"), (6, "64"), (7, "128")]:
        x = x0 + dx*(power+1)
        rule(x, y0, x, 92)
        label(x, 5, name, center=True)
    for v in (0, 25, 50, 75, 100):
        rule(x0, y0+.74*v, x0+dx*8, y0+.74*v)
        label(13, y0+.74*v-3, str(v), center=True)
    for h_fixed, color in [(False, teal), (True, rust)]:
        path = canvas.beginPath()
        for i in range(241):
            s = 2**(i/30-1)
            t = 1/s**2
            h = 4 if h_fixed else s
            value = exp(-t*h*h)*(-expm1(-4*t*(h+1)))/(2*t)
            (path.moveTo if i == 0 else path.lineTo)(x0+dx*i/30, y0+.74*value)
        canvas.setLineWidth(1.9)
        canvas.setStrokeColor(HexColor(color))
        if h_fixed:
            canvas.setDash(4, 2)
        canvas.drawPath(path)
    canvas.setDash()
    rule(263, 91, 279, 91, teal, 2)
    label(285, 88, "Rising energy   h = 1 / √t", teal, 8.8, True)
    canvas.setDash(4, 2)
    rule(263, 74, 279, 74, rust, 2)
    canvas.setDash()
    label(285, 71, "Fixed energy   h = 4", rust, 8.8, True)
    label(263, 51, "Horizontal axis     1 / √t   (log scale)", bold=True)
    label(263, 35, "Scalar curves for c = 1, before combining")
    label(263, 22, "the two spin entries. The fixed-energy")
    label(263, 9, "ratio approaches 10 as t decreases.")
    canvas.showPage()
    canvas.save()


if __name__ == "__main__":
    draw()
