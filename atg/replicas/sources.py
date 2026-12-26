"""Draw the paired swap experiment for Adelic ATG, Note 34."""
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
                   pagesize=(456, 131), invariant=1)
    paper.setTitle("A paired exchange with a reference input")
    ink, teal, rust = "#142D42", "#086D66", "#9B431F"

    def text(x, y, message, color=ink, size=8.5, bold=False):
        paper.setFillColor(HexColor(color))
        paper.setFont("VeraBd" if bold else "Vera", size)
        paper.drawCentredString(x, y, message)

    def box(x, y, label, color, w=102):
        paper.setFillColor(HexColor(color))
        paper.roundRect(x-w/2, y-12, w, 24, 4, fill=1, stroke=0)
        text(x, y-3, label, "#FFFFFF", 8.6, True)

    def arrow(x, end, y):
        paper.setStrokeColor(HexColor("#587380"))
        paper.setLineWidth(.85)
        paper.line(x, y, end, y)
        paper.line(end-4, y-3, end, y)
        paper.line(end-4, y+3, end, y)

    for x, label in [(56, "Two input records"), (227, "Equal weights"), (399, "Fixed readouts")]:
        text(x, 117, label, ink, 9, True)
    for y, a, b in [(86, "Signal", "Position i"), (43, "Reference", "Output a")]:
        box(56, y, a, ink)
        arrow(112, 161, y)
        arrow(293, 342, y)
        box(399, y, b, teal if y == 86 else rust)
    paper.setLineWidth(1.6)
    for y in [43, 86]:
        paper.setStrokeColor(HexColor(teal))
        paper.line(166, y, 288, y)
        paper.setStrokeColor(HexColor(rust))
        paper.line(166, y, 288, 129-y)
    text(227, 93, "Keep", teal, 8, True)
    text(227, 31, "Exchange", rust, 8, True)
    text(228, 6, "The recorded pair (i, a) does not include the swap decision.", ink, 8.8)
    paper.showPage()
    paper.save()


if __name__ == "__main__":
    draw()
