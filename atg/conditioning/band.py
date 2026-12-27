"""Vector diagram for Note 36. Rebuild with ReportLab and its Vera fonts."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    for font in ("Vera", "VeraBd"):
        path = Path(reportlab.__file__).parent / "fonts" / (font+".ttf")
        pdfmetrics.registerFont(TTFont(font, str(path)))
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 136), invariant=1)
    c.setTitle("A change of content shifts the entire permitted interval")
    ink, teal, rust, pale = "#142D42", "#086D66", "#9B431F", "#CBDADB"

    def label(x, y, t, size=8.8, col=ink, bold=False, center=False):
        c.setFillColor(HexColor(col))
        c.setFont("VeraBd" if bold else "Vera", size)
        (c.drawCentredString if center else c.drawString)(x, y, t)

    def block(x, y, w, col):
        c.setFillColor(HexColor(col))
        c.rect(x, y, w, 20, fill=1, stroke=0)

    label(3, 118, "A move from content c to content d > c", 9.6, ink, True)
    for x, t in [(102, "0"), (190, "u"), (330, "1"), (418, "1 + u")]:
        c.setStrokeColor(HexColor(pale))
        c.setLineWidth(.65)
        c.line(x, 31, x, 103)
        label(x, 19, t, 8.5, ink, False, True)
    for y, t in [(78, "Input band"), (43, "Output band")]:
        label(3, y+6, t, 8.8, ink, True)
    block(102, 78, 88, "#F5DECF")
    block(190, 78, 140, "#DAEFEB")
    block(190, 43, 140, "#DAEFEB")
    block(330, 43, 88, "#E7EEF1")
    label(146, 84, "Lost", 9, rust, True, True)
    label(260, 84, "Overlap", 9, teal, True, True)
    label(260, 49, "Overlap", 9, teal, True, True)
    label(374, 49, "Gained", 8.8, ink, False, True)
    label(102, 2, "Logarithmic real radius relative to c, in doubling units", 8.6, ink)
    c.showPage()
    c.save()


if __name__ == "__main__":
    draw()
