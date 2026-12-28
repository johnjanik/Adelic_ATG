"""Draw the measured reference rates from Note 54. Dependency: ReportLab."""
import sys
sys.dont_write_bytecode = True
from reference import arithmetic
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
               pagesize=(454, 161), invariant=1)
    c.setTitle("When an informative reference restores the rate")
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

    f = arithmetic()["changed probability"]
    x = lambda z: 42+789*z
    y = lambda v: 34+208*v
    label(6, 151, "Measured relative entropy divided by C(u)", bold=True, anchor="left")
    for i in range(6):
        t = i/10
        label(31, y(t)-2.3, f"{t:.1f}", anchor="right", size=8)
        segment(37, y(t), 438, y(t))
        label(x(t), 21, f"{t:.1f}", size=8)
    label(241, 4, "Fraction of negative unit signs", bold=True)
    segment(x(0), y(f), x(.5), y(f), ink, 1.5)
    label(x(.029), y(f)-12, "Joint rate", ink, anchor="left", bold=True)
    def rate(z):
        return min(f, 2*z*(1-z))
    for i in range(160):
        a, b = i/320, (i+1)/320
        segment(x(a), y(rate(a)), x(b), y(rate(b)), teal, 2.3)
    c.setFillColor(HexColor(rust))
    c.circle(x(.125), y(rate(.125)), 3.4, stroke=0, fill=1)
    label(x(.145), y(rate(.125)) - 4, "1/8 gives 7/32", rust, anchor="left", bold=True)
    label(x(.32), y(.346), "Reduced rate", teal, anchor="left", bold=True)
    c.save()


if __name__ == "__main__":
    draw()
