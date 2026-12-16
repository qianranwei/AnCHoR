"""Assemble the six comparison panels from the existing vector PDFs."""

from io import BytesIO
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import FloatObject, RectangleObject, TextStringObject
from pypdfium2 import PdfDocument
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfgen import canvas


WIDTH, HEIGHT = 560, 704
ROOT = Path(__file__).resolve().parents[1]
SC = ROOT / "compare"
ST = (ROOT / "spatial_compare" / "neighbor_expression_fusion"
      / "dlpfc-neighbor-fusion-sensitivity-20261214-1b3e42cb")


def update_name(page, expected, right_aligned):
    if not expected:
        return
    contents = page.get_contents()
    operations = contents.operations
    replacements = 0
    for i, (args, operator) in enumerate(operations):
        if operator != b"Tj" or args != ["ANCHOR"]:
            continue
        args[0] = TextStringObject("AnCHoR")
        if right_aligned:
            matrix, transform = operations[i - 1]
            assert transform == b"Tm"
            size = float(matrix[0])
            shift = stringWidth("ANCHOR", "Helvetica", size) - stringWidth("AnCHoR", "Helvetica", size)
            matrix[4] = FloatObject(float(matrix[4]) + shift)
        replacements += 1
    if replacements != expected:
        raise ValueError(f"Expected {expected} name replacements, found {replacements}")
    page.replace_contents(contents)


def place(output, file, box, *, trim=(0, 0, 1, 1), rename=0, right_aligned=False, stretch=False):
    source = PdfWriter()
    page = source.add_page(PdfReader(file).pages[0])
    update_name(page, rename, right_aligned)
    width, height = float(page.mediabox.width), float(page.mediabox.height)
    x0, top, x1, bottom = trim
    left, lower, right, upper = x0 * width, (1 - bottom) * height, x1 * width, (1 - top) * height
    page.cropbox = RectangleObject((left, lower, right, upper))
    source_width, source_height = right - left, upper - lower

    x, y, target_width, target_height = box
    kx, ky = target_width / source_width, target_height / source_height
    if not stretch:
        kx = ky = min(kx, ky)
    drawn_width, drawn_height = source_width * kx, source_height * ky
    x += (target_width - drawn_width) / 2
    y += (target_height - drawn_height) / 2
    transform = (Transformation().translate(-left, -lower).scale(kx, ky)
                 .translate(x, HEIGHT - y - drawn_height))
    output.merge_transformed_page(page, transform)


def panel_letters(output):
    overlay = BytesIO()
    label_canvas = canvas.Canvas(overlay, pagesize=(WIDTH, HEIGHT))
    label_canvas.setFont("Helvetica-Bold", 11)
    for letter, x, top in (("a", 17, 8), ("b", 367, 8), ("c", 12, 165),
                           ("d", 12, 389), ("e", 381, 389), ("f", 12, 511)):
        label_canvas.drawString(x, HEIGHT - top - 9, letter)
    label_canvas.save()
    output.merge_page(PdfReader(overlay).pages[0])


def main():
    writer = PdfWriter()
    page = writer.add_blank_page(width=WIDTH, height=HEIGHT)
    place(page, SC / "ari_updated_seed130.pdf", (29, 9, 149, 150),
          trim=(.022, .014, .996, .959), rename=1, right_aligned=True)
    place(page, SC / "nmi_updated_seed130.pdf", (196, 9, 149, 150),
          trim=(.022, .014, .996, .959), rename=1, right_aligned=True)
    place(page, SC / "anchor-radar-seed130-6d437535017e/metrics_radar_updated_seed130.pdf",
          (383, 9, 158, 148), trim=(.008, .006, .922, 1), rename=1)
    place(page, SC / "umap/Adam/adam-umap-seed130-779849574f0e/Adam_umap_seed130.pdf",
          (24, 165, 513, 218), trim=(.007, .002, .98, .999))
    place(page, ST / "metrics8_latest.pdf", (26, 386, 333, 116),
          trim=(.005, .01, .998, .982), rename=2, right_aligned=True, stretch=True)
    place(page, ST / "metrics_radar_latest.pdf", (397, 386, 148, 115),
          trim=(.034, .044, .846, .924))
    place(page, ST / "151672_spatial_latest.pdf", (36, 507, 487, 190),
          trim=(.018, .011, .98, .981))
    panel_letters(page)

    path = SC / "anchor_single_cell_spatial_comparison"
    pdf = path.with_suffix(".pdf")
    writer.add_metadata({"/Title": "AnCHoR single-cell and spatial transcriptomics comparisons"})
    page.compress_content_streams()
    writer.write(pdf)

    check = PdfDocument(pdf)
    sheet = check[0]
    text = sheet.get_textpage().get_text_range()
    rendered = sheet.render(scale=5).to_pil()
    assert len(check) == 1 and rendered.size == (WIDTH * 5, HEIGHT * 5)
    assert "ANCHOR" not in text and text.count("AnCHoR") == 8
    assert "Silhouette: 0.311" in text and "ARI: 0.582" in text
    rendered.save(path.with_suffix(".png"), dpi=(360, 360))
    return pdf


if __name__ == "__main__":
    print(main())
