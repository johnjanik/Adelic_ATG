"""Draw finite Fourier window kernels for Adelic ATG 31."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    fonts = Path(reportlab.__file__).parent / "fonts"
    for font in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(font, str(fonts / (font + ".ttf"))))
    canvas = Canvas(str(Path(__file__).with_suffix(".pdf")),
                    pagesize=(456, 155), invariant=1)
    canvas.setTitle("Four Fourier windows at twelve labels")
    ink, teal, rust = "#142D42", "#086D66", "#9B431F"

    def label(x, y, title, size=8, color=ink, bold=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("VeraBd" if bold else "Vera", size)
        canvas.drawCentredString(x, y, title)

    for index, b in enumerate((1, 3, 6, 12)):
        mid = 57 + index * 114
        label(mid, 144, f"b = {b}", 9, ink, True)
        label(mid, 131, f"{12 * b} frequencies", 8)
        for i in range(12):
            for j in range(12):
                col = "#E4EBEF" if (i-j) % b else (rust if i == 1 else teal)
                canvas.setFillColor(HexColor(col))
                canvas.rect(mid-48+j*8, 28+(11-i)*8, 7.4, 7.4, stroke=0, fill=1)
        count = 12 // b
        label(mid, 13, f"{count} " + ("match" if count == 1 else "matches")
              + " in row 1", 8, rust, True)
        label(mid, 1, "Rank " + str(b), 8, teal)
    canvas.showPage()
    canvas.save()


if __name__ == "__main__":
    draw()
