"""Draw the integral reference experiment for Adelic ATG, Note 35."""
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
                   pagesize=(456, 119), invariant=1)
    paper.setTitle("The reported position reveals the branch")
    ink, teal, rust = "#142D42", "#086D66", "#9B431F"

    def text(x, y, message, color=ink, size=8.5, bold=False):
        paper.setFillColor(HexColor(color))
        paper.setFont("VeraBd" if bold else "Vera", size)
        paper.drawCentredString(x, y, message)

    def tile(x, y, w, top, bottom, fill):
        paper.setFillColor(HexColor(fill))
        paper.roundRect(x-w/2, y-20, w, 40, 4, stroke=0, fill=1)
        text(x, y+3, top, ink, 9, True)
        text(x, y-11, bottom, ink, 8.3)

    text(60, 107, "Reported position", ink, 8.6, True)
    text(224, 107, "Arithmetic arm", ink, 8.6, True)
    text(391, 107, "Yes probabilities", ink, 8.6, True)
    for y, pos, prob, arm, support, law, verdict, fill in [
            (77, "Nonintegral", "Probability 1/2", "Reference", "Eight integral cells",
             "Both signs give 1", "No sign revealed", "#E9F0F3"),
            (28, "Integral", "Probability 1/2", "Signal", "Four occupied cells",
             "Even 1     Odd 0", "Sign identified", "#DDF1EB")]:
        tile(60, y, 118, pos, prob, fill)
        tile(224, y, 120, arm, support, fill)
        tile(391, y, 126, law, verdict, fill)
        for a,b in [(124,159),(289,323)]:
            paper.setStrokeColor(HexColor(teal))
            paper.setLineWidth(1)
            paper.line(a,y,b,y)
            paper.line(b-4,y-3,b,y)
            paper.line(b-4,y+3,b,y)
    paper.showPage()
    paper.save()


if __name__ == "__main__":
    draw()
