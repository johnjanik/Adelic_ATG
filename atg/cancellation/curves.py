"""Draw the exact finite experiment on page 7 of Note 49."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from cancellation import block_kernel, sign_table


def draw():
    for font in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(font, str(
            Path(reportlab.__file__).parent / "fonts" / (font + ".ttf"))))
    ink, teal, orange, blue = "#142D42", "#08716A", "#9B431F", "#456478"
    canvas = Canvas(str(Path(__file__).with_suffix(".pdf")),
                    pagesize=(454, 241), invariant=1)
    canvas.setTitle("Eight pointer words and their opposite-step correlations")

    def text(x, y, s, color=ink, size=8.3, bold=False, center=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", size)
        (canvas.drawCentredString if center else canvas.drawString)(x, y, s)

    a = sign_table(8, 8)
    for offset, data, title, heading in [
            (0, a, "One step", "Pointer word"),
            (235, block_kernel(a), "Opposite steps", "Second class")]:
        text(offset+3, 230, title, ink, 10.6, True)
        text(offset+3, 214, "Class", blue)
        text(offset+121, 214, heading, blue, center=True)
        for j in range(8):
            text(offset+36+24*j, 200, f"{j:03b}", center=True)
        for i, row in enumerate(data):
            base = 174-i*22
            text(offset+1, base+7, f"{i:03b}")
            for j, v in enumerate(row):
                x = offset+25+j*24
                fill = orange if v < 0 else teal if v == 1 else "#D9E7E7"
                canvas.setFillColor(HexColor(fill))
                canvas.roundRect(x, base, 22, 20, 1.6, fill=1, stroke=0)
                s = ("+" if v > 0 else "−") if not offset else ("1" if v == 1 else "½")
                text(x+11, base+6.6, s, ink if v < 1 and v > 0 else "#FFFFFF",
                     size=9.2, bold=True, center=True)
        text(offset+3, 4, "One negative word in each row" if not offset
             else "One perfect match in each row", blue)
    canvas.save()


if __name__ == "__main__":
    draw()
