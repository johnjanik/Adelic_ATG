"""Draw the exact mass threshold from Note 51. Dependency: ReportLab."""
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
               pagesize=(454, 176), invariant=1)
    c.setTitle("Minimum identity mass for cancellation under commuting expectations")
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
        return 40+36.2*(n-1)

    def y(a):
        return 36+452*(a-.5)

    label(5, 164, "Required identity probability", bold=True, anchor="left")
    for j in range(6):
        a = .5+j/20
        label(30, y(a)-2.9, f"{a:.2f}", anchor="right")
        segment(35, y(a), 448, y(a))
    c.setDash(3, 2)
    segment(35, y(.60), 448, y(.60), rust, 1)
    segment(x(4), y(.60), x(4), y(.5), rust, 1)
    c.setDash()
    for n in range(1, 13):
        color = rust if n == 4 else teal
        bound = .5+.5/(n+1)
        if n < 12:
            segment(x(n), y(bound), x(n+1), y(.5+.5/(n+2)), teal, 1.5)
        c.setFillColor(HexColor(color))
        c.circle(x(n), y(bound), 3.6 if n == 4 else 2.9, stroke=0, fill=1)
        label(x(n), 21, str(n), rust if n == 4 else ink, bold=n == 4)
    segment(x(4)+4, y(.60)+3, 189, 116, rust, .9)
    label(193, 117, "At 60%, four pairs suffice.", rust, "left", True)
    label(193, 104, "At exactly 50%, no finite count suffices.", ink, "left")
    label(242, 3, "Largest number of opposite pairs tested", bold=True)
    c.save()


if __name__ == "__main__":
    draw()
