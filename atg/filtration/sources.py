"""Illustrate transport of modular source sets for Adelic ATG 30."""
from pathlib import Path
from math import log
import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    fonts = Path(reportlab.__file__).parent / "fonts"
    for font in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(font, str(fonts / (font + ".ttf"))))
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(456, 157), invariant=1)
    c.setTitle("One residue class from two modular sources")
    ink, teal, rust = "#142D42", "#086D66", "#9B431F"

    def label(x, y, title, size=8, color=ink, bold=False):
        c.setFillColor(HexColor(color))
        c.setFont("VeraBd" if bold else "Vera", size)
        c.drawCentredString(x, y, str(title))

    for j, (b, h) in enumerate([(3, 0), (3, 1), (6, 1)]):
        mid = 76 + 152*j
        head = ("Shift 4/3", "Add one to both inputs", "Shift 7/6, then add 1 or 4")[j]
        label(mid, 144, head, 8.1, ink, True)
        label(mid, 130, ("Zero class mod 3", "Class 1 mod 3", "Two classes mod 6")[j])
        baseline = 46
        high = 75
        for i in range(6):
            x = mid+(i-2.5)*20
            c.setFillColor(HexColor("#EAF0F2"))
            c.rect(x-9, baseline, 18, high, stroke=0, fill=1)
            if (i-h) % 3 == 0:
                cut = high*log(1+1/b)/log(2)
                c.setFillColor(HexColor(rust if j == 2 and i == 4 else teal))
                c.rect(x-9, baseline+cut, 18, high-cut, stroke=0, fill=1)
                if j == 2:
                    label(x, 87, "+"+str(i), 8, "#FFFFFF", True)
            label(x, baseline-12, i)
        label(mid, 19, "Depth above "+format(log(1+1/b), ".3f"), 8, teal, True)
    label(228, 2, "Columns show labels modulo six. Depth increases upward from zero to log 2.", 8.3)
    c.showPage()
    c.save()


if __name__ == "__main__":
    draw()
