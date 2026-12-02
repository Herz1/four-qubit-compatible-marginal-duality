"""Build with Tectonic; optionally render every page using PyMuPDF."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[1]
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--tectonic",default="tectonic")
    parser.add_argument("--render",action="store_true")
    parser.add_argument("--render-only",action="store_true")
    args=parser.parse_args()
    paper=ROOT/"paper"
    if not args.render_only:
        subprocess.run([args.tectonic,"--keep-logs","--keep-intermediates","main.tex"],cwd=paper,check=True)
    pdf=paper/"main.pdf"
    if not pdf.exists():raise FileNotFoundError(pdf)
    print("PDF SHA256:",hashlib.sha256(pdf.read_bytes()).hexdigest())
    if args.render or args.render_only:
        import pymupdf
        out=ROOT/"tmp"/"pdf-review";out.mkdir(parents=True,exist_ok=True)
        doc=pymupdf.open(pdf);pages=[]
        for i,page in enumerate(doc):
            page.get_pixmap(dpi=120).save(str(out/f"page-{i+1:02d}.png"))
            text=page.get_text()
            pages.append({"page":i+1,"width_pt":round(page.rect.width,3),
                          "height_pt":round(page.rect.height,3),
                          "text_characters":len(text)})
        record={"pdf":"paper/main.pdf","sha256":hashlib.sha256(pdf.read_bytes()).hexdigest(),
                "pages":len(doc),"render_dpi":120,"page_metrics":pages,
                "visual_review":"pending; rendered pages must be inspected before marking complete"}
        (out/"render-record.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
        print("Rendered",len(doc),"pages to",out)
if __name__=="__main__":
    main()
