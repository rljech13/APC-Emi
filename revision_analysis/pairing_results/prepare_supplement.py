"""Wrap the existing, verified pairing-score plot as Figure S5; no calculations."""
from pathlib import Path
import hashlib
import json
import sys
from reportlab.platypus import SimpleDocTemplate, Paragraph, Image, Spacer
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.units import mm
import reportlab

ROOT = Path(__file__).resolve().parent
image = ROOT / 'Figure_R2_7_ipTM.png'
caption = (ROOT / 'Figure_R2_7_caption.txt').read_text().strip()
out = ROOT / 'Figure_S5_pairing_scores.pdf'
styles = getSampleStyleSheet()
styles.add(ParagraphStyle(name='FigureCaption',fontName='Helvetica',fontSize=9,leading=12))
doc = SimpleDocTemplate(str(out),pagesize=landscape(A4),leftMargin=16*mm,
                       rightMargin=16*mm,topMargin=12*mm,bottomMargin=12*mm)
story = [Paragraph('Figure S5. Interface-confidence scores for all four allele combinations',styles['Heading2']),
         Spacer(1,3*mm), Image(str(image),width=265*mm,height=265*mm*1460/2880),
         Spacer(1,3*mm),Paragraph(caption,styles['FigureCaption'])]
doc.build(story)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
receipt={'source_plot_sha256':sha(image),'source_caption_sha256':sha(ROOT/'Figure_R2_7_caption.txt'),
         'script_sha256':sha(Path(__file__)),'output_pdf_sha256':sha(out),
         'python':sys.version,'reportlab':reportlab.Version,
         'note':'Existing plot and caption reused without rescoring or changing point positions.'}
(ROOT/'supplement_receipt.json').write_text(json.dumps(receipt,indent=2))
print(out)
