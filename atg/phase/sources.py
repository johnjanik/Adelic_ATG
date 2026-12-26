"""Draw the four-cell phase comparison for Adelic ATG, Note 33."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    fonts = Path(reportlab.__file__).parent / "fonts"
    for font in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(font, str(fonts/(font+".ttf"))))
    paper = Canvas(str(Path(__file__).with_suffix(".pdf")),
                   pagesize=(456, 129), invariant=1)
    paper.setTitle("The same density gives two different answers")
    ink, teal, rust = "#142D42", "#086D66", "#9B431F"

    def text(x, y, message, color=ink, size=8.5, bold=False):
        paper.setFillColor(HexColor(color))
        paper.setFont("VeraBd" if bold else "Vera", size)
        paper.drawCentredString(x, y, message)

    def cell(x, y, width, color, message):
        paper.setFillColor(HexColor(color))
        paper.roundRect(x-width/2, y-12, width, 24, 3, fill=1, stroke=0)
        text(x, y-3.5, message, "#FFFFFF" if message else ink, 10, True)

    text(130, 116, "Input amplitudes", ink, 9, True)
    text(350, 116, "Output probability", ink, 9, True)
    for i, idx in enumerate((4, 36, 60, 28)):
        text(76+36*i, 98, str(idx))
    for x, label in [(305, "Inside"), (393, "Outside")]:
        text(x, 98, label)
    for j, signs in enumerate(((1, -1, 1, -1), (1, -1, -1, 1))):
        y = 78-35*j
        text(26, y-3, ("Even", "Odd")[j], ink, 9, True)
        for i, sign in enumerate(signs):
            cell(76+36*i, y, 31, teal if sign == 1 else rust, f"{sign:+d}")
        paper.setStrokeColor(HexColor(ink))
        paper.setLineWidth(1)
        paper.line(211, y, 251, y)
        paper.line(245, y+4, 251, y)
        paper.line(245, y-4, 251, y)
        for i, x in enumerate((305, 393)):
            cell(x, y, 80, (teal if i == 0 else rust) if i == j else "#EAF0F2",
                 "100%" if i == j else "")
            if i != j:
                text(x, y-3.5, "0%", ink, 10)
    text(130, 10, "Each cell has probability 1/4.")
    text(350, 10, "The window detects one bit.")
    paper.showPage()
    paper.save()


if __name__ == "__main__":
    draw()
