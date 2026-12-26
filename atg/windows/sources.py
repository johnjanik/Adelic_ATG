"""Vector diagram of two Fourier orbits for Adelic ATG, Note 32."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw():
    fonts = Path(reportlab.__file__).parent / "fonts"
    for name in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(name, str(fonts/(name+".ttf"))))
    page = Canvas(str(Path(__file__).with_suffix(".pdf")),
                  pagesize=(456, 122), invariant=1)
    page.setTitle("Two Fourier orbits in one joint resolution")
    ink, teal, rust = "#142D42", "#086D66", "#9B431F"

    def label(x, y, text, size=8, color=ink, bold=False):
        page.setFont("VeraBd" if bold else "Vera", size)
        page.setFillColor(HexColor(color))
        page.drawCentredString(x, y, text)

    def arrow(x, y, dx, dy):
        page.setLineWidth(1.05)
        page.setStrokeColor(HexColor(rust))
        page.line(x, y, x+dx, y+dy)
        sign = 1 if dx+dy > 0 else -1
        for off in (-2.5, 2.5):
            page.line(x+dx, y+dy, x+dx+(off if dy else -sign*4),
                      y+dy+(off if dx else -sign*4))

    for j in range(4):
        cx = 120+80*j
        label(cx, 111, f"Step {j}", 8.5, ink, True)
        for p, y in ((3, 78), (5, 17)):
            page.setFillColor(HexColor(teal if p == 3 else "#E3EBF0"))
            page.roundRect(cx-27, y, 54, 23, 4, stroke=0, fill=1)
            label(cx, y+8, f"v({p}, {j})", 8.4, "#FFFFFF" if p == 3 else ink, True)
            if j < 3:
                arrow(cx+30, y+11.5, 20, 0)
        arrow(cx, 44, 0, 29)
        arrow(cx, 74, 0, -29)
    for x, y, text, col in [(41, 87, "Order 3", teal), (41, 26, "Order 5", ink),
                            (422, 87, "Inside", teal), (422, 26, "Outside", ink),
                            (41, 56, "Rotate", rust)]:
        label(x, y, text, 8.4, col, True)
    label(228, 2, "Fourier advances each row. After step 3 it returns to step 0.", 8.3)
    page.showPage()
    page.save()


if __name__ == "__main__":
    draw()
