"""Finite agreement of the parity lift with the simultaneous shift 8/7."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    fonts = Path(reportlab.__file__).parent / "fonts"
    for face in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(face, str(fonts / (face + ".ttf"))))
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(456, 156), invariant=1)
    c.setTitle("Agreement with the simultaneous shift 8/7")
    ink, teal, rust, grid = "#142D42", "#086D66", "#9B431F", "#C4D4D7"

    def label(x, y, value, size=8, color=ink, bold=False, align="left"):
        c.setFillColor(HexColor(color))
        c.setFont("VeraBd" if bold else "Vera", size)
        draw_text = {"left": c.drawString, "center": c.drawCentredString,
                     "right": c.drawRightString}[align]
        draw_text(x, y, str(value))

    def line(x, y, end, top, col, width=.65):
        c.setLineWidth(width)
        c.setStrokeColor(HexColor(col))
        c.line(x, y, end, top)

    label(1, 143, "Agreement with the shift 8/7", 10, ink, True)
    label(454, 143, "One seed, parity controls the sign at three", align="right")
    for pct in (100, 75, 50):
        y = 29 + 1.76*(pct-50)
        line(36, y, 454, y, grid)
        label(29, y-3, f"{pct}%", align="right")
    line(36, 117, 454, 117, teal, 1.7)
    label(39, 124, "Observed average fixes the shift", 8, teal, True)
    points = [(55+70*i, 29+88*3**(-1-i)) for i in range(5)]
    for i, (x, y) in enumerate(points):
        if i:
            line(*points[i-1], x, y, rust, 1.4)
        c.setFillColor(HexColor(rust))
        c.circle(x, y, 3, fill=1, stroke=0)
        label(x, y+8, f"{(1+3**(-1-i))*50:.2f}%", 8, rust, True, "center")
        label(x, 12, f"mod {3**(i+1)}", align="center")
    c.setDash(3, 2)
    line(*points[-1], 454, 29, rust, 1.2)
    label(451, 12, "all digits", align="right")
    label(451, 39, "50% limit", 8, rust, True, "right")
    label(451, 84, "Reversible map with the seed visible", 8, rust, True, "right")
    c.showPage()
    c.save()


if __name__ == "__main__":
    draw()
