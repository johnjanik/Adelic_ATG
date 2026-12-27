"""A vector figure of finite returns and exact identity weights in Note 47."""
from pathlib import Path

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
                    pagesize=(454, 201), invariant=1)
    canvas.setTitle("As the phase concentrates, the return can approach one and the atom zero")

    def text(x, y, value, color=ink, bold=False, center=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", 8.7)
        (canvas.drawCentredString if center else canvas.drawString)(x, y, value)

    def rule(x, y, r, s, color=line, width=.5):
        canvas.setLineWidth(width)
        canvas.setStrokeColor(HexColor(color))
        canvas.line(x, y, r, s)

    for x, label, color in [(52, "Eight-slot return", teal), (244, "Identity weight", rust)]:
        rule(x, 191, x+17, 191, color, 2)
        text(x+23, 188, label, color, True)

    def x(j):
        return 37+(j-1)*35

    def y(prob):
        return 36+132*prob

    for i in range(5):
        rule(x(1), y(i/4), x(12), y(i/4))
        text(15, y(i/4)-3, str(i/4).rstrip("0").rstrip("."), center=True)
    for j in range(1, 13):
        text(x(j), 19, str(2**j), center=True)

    def point(j, use_return):
        size = 2**j
        prob = 1/size
        if use_return:
            # Count all ordered pairs of the eight levels.
            overlap = sum(max(0, 1-abs(r-s)/size)**2
                          for r in range(8) for s in range(8))/64
            prob += (1-prob)*overlap
        return x(j), y(prob)

    for use_return, color in [(True, teal), (False, rust)]:
        for j in range(1, 12):
            rule(*point(j, use_return), *point(j+1, use_return), color, 1.7)
        for j in range(1, 13):
            canvas.setFillColor(HexColor(color))
            canvas.circle(*point(j, use_return), 2.9, stroke=0, fill=1)
    text(x(10), 149, "0.994888", teal, True, True)
    text(x(10), 49, "1/1024", rust, True, True)
    text(225, 3, "Fejér order M (logarithmic scale)", center=True)
    canvas.save()


if __name__ == "__main__":
    draw()
