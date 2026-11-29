"""Render report/report.md to a self-contained report/report.html (figure embedded) and, if Playwright is
available, report/report.pdf (US Letter)."""
import base64, pathlib, markdown
ROOT = pathlib.Path(__file__).resolve().parents[1]
md = (ROOT / "report" / "report.md").read_text()
img = base64.b64encode((ROOT / "figures" / "figure_page.png").read_bytes()).decode()
md = md.replace("](FIGURE)", f"](data:image/png;base64,{img})")
body = markdown.markdown(md, extensions=["tables"])
css = """body{font-family:Georgia,serif;font-size:10.5pt;line-height:1.38;max-width:7in;margin:0.4in auto;color:#111}
h1{font-size:15pt;margin:0 0 4pt}h2{font-size:12.5pt;margin:12pt 0 4pt;border-bottom:1px solid #999}h3{font-size:10.5pt;margin:8pt 0 2pt}
p,li{margin:3pt 0}blockquote{background:#fff6d6;border-left:3px solid #d9a400;margin:6pt 0;padding:2pt 8pt}
img{width:100%;max-height:7.6in;object-fit:contain}code{font-size:9pt}.pagebreak{page-break-before:always}@page{size:letter;margin:0.6in}"""
html = f"<!doctype html><html><head><meta charset='utf-8'><title>BME6120 Project 4 report</title><style>{css}</style></head><body>{body}</body></html>"
(ROOT / "report" / "report.html").write_text(html)
try:
    from playwright.sync_api import sync_playwright
    with sync_playwright() as p:
        b = p.chromium.launch(); pg = b.new_page(); pg.set_content(html, wait_until="load")
        pg.pdf(path=str(ROOT / "report" / "report.pdf"), format="Letter", margin={"top": "0.6in", "bottom": "0.6in", "left": "0.6in", "right": "0.6in"})
        b.close()
except Exception as e:
    print("PDF skipped:", e)
print("built")
