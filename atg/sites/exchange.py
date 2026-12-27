"""Draw the two ways to repeat a paired experiment, Note 50."""
from pathlib import Path
import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    for f in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(
            f, str(Path(reportlab.__file__).parent / "fonts" / (f + ".ttf"))))
    c = Canvas(str(Path(__file__).with_suffix(".pdf")),
               pagesize=(454, 175), invariant=1)
    c.setTitle("Exchange the first record between two repetitions")
    ink, teal, rust, gray = "#142d42", "#086d66", "#9b431f", "#c6d7da"

    def label(x, y, s, col=ink, size=8, bold=False):
        c.setFillColor(HexColor(col))
        c.setFont("VeraBd" if bold else "Vera", size)
        c.drawCentredString(x, y, s)

    def box(x, y, w, s, color):
        c.setFillColor(HexColor(color))
        c.roundRect(x-w/2, y-10, w, 20, 3, fill=1, stroke=0)
        label(x, y-3, s, "#ffffff", 8.5, True)

    def line(x1, y1, x2, y2, col, width=1.15):
        c.setStrokeColor(HexColor(col))
        c.setLineWidth(width)
        c.line(x1, y1, x2, y2)

    line(227, 9, 227, 170, gray, .7)
    for j, base in enumerate((112, 342)):
        label(base, 161, ["One pointer for all four", "A fresh pointer for each pair"][j],
              ink, 9.45, True)
        for trial in (0, 1):
            cx = base + (trial-.5)*110
            color = rust if trial and j else teal
            for side in (0, 1):
                x = cx + (side-.5)*48
                line(cx if j else base, 124, x, 93, color)
                box(x, 83, 40, ("A" if not side else "B")+str(trial+1), color)
            if j:
                box(cx, 134, 68, "pointer "+("u" if trial else "t"), color)
        if not j:
            box(base, 134, 68, "pointer t", teal)
        x, y = base-79, base+31
        for pt in (x, y):
            line(pt, 70, pt, 54, ink)
            for t in (-1, 1):
                line(pt, 70, pt+t*3, 65, ink)
        line(x, 54, y, 54, ink)
        label((x+y)/2, 41, "Exchange A1 and A2", ink, 8.2)
        label(base, 22, ("All four use the same value." if not j else
                         "The exchange changes the pairing."), color, 8.2, True)
        label(base, 7, ("The operation commutes with the flip." if not j else
                        "The two products can differ."), ink, 8)
    c.save()


if __name__ == "__main__":
    draw()
