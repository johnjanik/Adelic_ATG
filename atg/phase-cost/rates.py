"""Draw the phase cost per trial from Note 53. Dependency: ReportLab."""
import sys
sys.dont_write_bytecode = True
from phase_cost import trials, phase_cost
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
               pagesize=(454, 196), invariant=1)
    c.setTitle("Cost per trial before and after forgetting one shared sign")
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

    def x(m):
        return 47+391*m/64

    def y(z):
        return 41+114*z/.14

    label(4, 181, "Relative entropy per trial, in nats", bold=True, anchor="left")
    for i in range(8):
        v = .02*i
        label(36, y(v)-2.9, f"{v:.2f}", anchor="right")
        segment(42, y(v), 446, y(v))
    for i in range(0, 65, 8):
        label(x(i), 24, str(i))
        segment(x(i), 38, x(i), 41)
    label(238, 4, "Number of perturbed trials out of 64", bold=True)
    series = [trials(64, i, .25)["reduced per trial"] for i in range(65)]
    cost = phase_cost(.25)
    c.setDash(3, 2)
    segment(x(32), y(cost/2), x(64), y(cost), ink, 1.4)
    c.setDash()
    for i in range(64):
        segment(x(i), y(cost*min(i, 64-i)/64),
                x(i+1), y(cost*min(i+1, 63-i)/64), teal, 1.85)
        segment(x(i), y(series[i]), x(i+1), y(series[i+1]), rust, 1.65)
    for i in range(0, 65, 8):
        c.setFillColor(HexColor(rust))
        c.circle(x(i), y(series[i]), 2.4, stroke=0, fill=1)
    label(x(60), y(.125), "Joint cost", ink, anchor="right", bold=True)
    label(x(30), y(.07), "Reduced limit", teal, anchor="right", bold=True)
    label(x(32), y(.017), "64 trials", rust, bold=True)
    c.save()


if __name__ == "__main__":
    draw()
