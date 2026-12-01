"""Correct Figure S1 labels in the original vector artwork; no model changes."""
from pathlib import Path
import base64
import hashlib
import json
import struct
import subprocess
import shutil
import sys
import xml.etree.ElementTree as ET

PROJECT = Path(__file__).resolve().parents[1]
SOURCE = Path(__file__).resolve().parent / 'source'
OUT = Path(__file__).resolve().parent
NS = 'http://www.w3.org/2000/svg'
ET.register_namespace('', NS)
ET.register_namespace('xlink', 'http://www.w3.org/1999/xlink')

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def image_records(root):
    result = []
    for el in root.iter(f'{{{NS}}}image'):
        href = el.attrib['{http://www.w3.org/1999/xlink}href']
        result.append({'image_sha256': hashlib.sha256(base64.b64decode(href.split(',', 1)[1])).hexdigest(),
                       'geometry': {k:v for k,v in el.attrib.items() if 'href' not in k}})
    return result

def render():
    tree = ET.parse(SOURCE / 'Figure_3_v1.svg')
    root = tree.getroot()
    images_before = image_records(root)
    width, height = struct.unpack('>II', (SOURCE / 'Figure_S1.png').read_bytes()[16:24])
    # Figure_S1.png contains only the four upper panels of the vector source.
    # Retain its exact aspect ratio; the lower exploratory panels are outside this viewport.
    vw = float(root.attrib['viewBox'].split()[2])
    vh = vw * height / width
    root.set('height', f'{vh:.9f}pt')
    root.set('viewBox', f'0 0 {vw} {vh:.9f}')
    root.set('overflow', 'hidden')
    replacements = {
        'Pose reproduces the Cdc20–Hsl1 reference':
            '5G04 reference (cryo-EM resolution: 3.9 Å)',
        'same contacts; RMSD 0.5–0.6 Å vs 3.9 Å cryo-EM reference':
            'D-box backbone RMSD: 0.59 Å (V); 0.53 Å (N)',
    }
    found = []
    for el in root.iter(f'{{{NS}}}text'):
        old = ''.join(el.itertext())
        if old in replacements:
            assert len(el) == 0
            el.text = replacements[old]
            found.append(old)
    assert set(found) == set(replacements)
    assert image_records(root) == images_before
    svg = OUT / 'Figure_S1_revised.svg'
    tree.write(svg, encoding='utf-8', xml_declaration=True)
    png = OUT / 'Figure_S1_revised.png'
    if shutil.which('rsvg-convert'):
        subprocess.run(['rsvg-convert', '-w', str(width), '-h', str(height), '-o', str(png), str(svg)],check=True)
    else:
        import cairosvg
        cairosvg.svg2png(url=str(svg),write_to=str(png),output_width=width,output_height=height)
    receipt = {'source_svg_sha256':sha(SOURCE/'Figure_3_v1.svg'),
               'source_png_sha256':sha(SOURCE/'Figure_S1.png'),
               'output_svg_sha256':sha(svg),'output_png_sha256':sha(png),
               'source_png_dimensions':[width,height], 'viewport':[vw,vh],
               'replacements':replacements,'embedded_structural_images':images_before,
               'all_four_embedded_images_and_geometry_unchanged':len(images_before)==4,
               'script_sha256':sha(Path(__file__)),'python':sys.version,
               'renderer':subprocess.check_output(['rsvg-convert','--version'],text=True).strip() if shutil.which('rsvg-convert') else 'cairosvg'}
    (OUT/'render_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2))
    print(json.dumps({'output':str(png),'images_unchanged':True,'labels_replaced':len(found)}))

def pdf():
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.units import mm
    styles=getSampleStyleSheet()
    styles.add(ParagraphStyle(name='CaptionFigure',fontName='Helvetica',fontSize=9,leading=12))
    caption=(OUT/'caption.txt').read_text().strip()
    doc=SimpleDocTemplate(str(OUT/'Figure_S1_revised.pdf'),pagesize=A4,
                         leftMargin=14*mm,rightMargin=14*mm,topMargin=15*mm,bottomMargin=15*mm)
    width,height=struct.unpack('>II',(OUT/'Figure_S1_revised.png').read_bytes()[16:24])
    doc.build([Paragraph('Figure S1. Docking of the Emi2 D-box on Cdc20',styles['Heading2']),
               Image(str(OUT/'Figure_S1_revised.png'),width=182*mm,height=182*mm*height/width),
               Spacer(1,5*mm),Paragraph(caption,styles['CaptionFigure'])])
    print(OUT/'Figure_S1_revised.pdf')

if __name__=='__main__':
    {'render':render,'pdf':pdf}[sys.argv[1]]()
