"""Draw the depth-grid visibility curves from Note 52. Dependency: ReportLab."""
from math import log1p
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    for font in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(font, str(
            Path(reportlab.__file__).parent / "fonts" / (font + ".ttf"))))
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 190), invariant=1)
    c.setTitle("Probability that a shifted grid separates a rational step")
    ink, teal, rust, line = "#142d42", "#086d66", "#9b431f", "#cedfdf"

    def label(x, y, s, fill=ink, anchor="center", bold=False, size=8.6):
        c.setFillColor(HexColor(fill))
        c.setFont("VeraBd" if bold else "Vera", size)
        method = {"center": c.drawCentredString, "left": c.drawString,
                  "right": c.drawRightString}[anchor]
        method(x, y, s)

    def segment(x1, y1, x2, y2, col=line, weight=.65):
        c.setLineWidth(weight)
        c.setStrokeColor(HexColor(col))
        c.line(x1, y1, x2, y2)

    def x(n):
        return 43+401*(n-2)/126

    def y(z):
        return 38+117*z

    label(5, 176, "Chance of landing in different intervals", bold=True, anchor="left")
    for k in range(5):
        z = k/4
        label(32, y(z)-3, f"{z:.0%}", anchor="right")
        segment(39, y(z), 448, y(z))
    for n in (2, 16, 32, 48, 64, 80, 96, 112, 128):
        segment(x(n), 35, x(n), 38)
        label(x(n), 22, str(n))
    label(241, 3, "Numerator A of the mark A / (A − 1)", bold=True)
    for h, col in ((.02, teal), (.1, rust)):
        def vis(k):
            return min(1., log1p(1/(k-1))/h)

        for n in range(2, 128):
            segment(x(n), y(vis(n)), x(n+1), y(vis(n+1)), col, 1.7)
        label(x(75), y(vis(75))+9, f"Width {h:.2f}", col, anchor="left", bold=True)
        n = 101
        c.setFillColor(HexColor(col))
        c.circle(x(n), y(vis(n)), 3.2, stroke=0, fill=1)
        label(x(n)+6, y(vis(n))+5, f"{vis(n):.1%}", col, anchor="left", bold=True)
    c.save()


if __name__ == "__main__":
    draw()
