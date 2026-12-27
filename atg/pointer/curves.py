"""Vector grids of the two sign codings in Note 48."""
from pathlib import Path

from pointer import grid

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
                    pagesize=(454, 220), invariant=1)
    canvas.setTitle("What can six binary digits certify?")

    def text(x, y, value, color=ink, bold=False, center=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", 8.7)
        (canvas.drawCentredString if center else canvas.drawString)(x, y, value)

    colors = ["#DAE4E9", "#EAA34E", "#08776B"]

    def cell(x, y, w, h, color):
        canvas.setFillColor(HexColor(color))
        canvas.roundRect(x, y, w, h, 1.5, fill=1, stroke=0)

    for x, tag, i in ((4, "Certifies identity", 2), (148, "Still undecided", 1),
                      (302, "Negative sign seen", 0)):
        cell(x, 205, 11, 10, colors[i])
        text(x+16, 207, tag)
    for index, row in enumerate(grid(4)):
        y = 183-index*96
        text(4, y, ("Visible rule", "Progressive rule")[index], ink, True)
        text(365, y, f"{row.count(2)} certified", teal, True)
        for r in range(4):
            text(6, y-18-16*r, f"{r:02b}")
            for j in range(16):
                cell(26+26.5*j, y-21-16*r, 24, 13, colors[row[16*r+j]])
    canvas.save()


if __name__ == "__main__":
    draw()
