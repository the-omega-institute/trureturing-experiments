"""Read bounded primary Wilton literature and its published correction.

Python >=3.12 and pypdf. PDFs are read in memory and not retained on disk.
Extracted quotations are source evidence, not validation of local numerics.
"""
from __future__ import annotations
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,io,json,re,sys,urllib.request
from pypdf import PdfReader

assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent
SOURCES=(
    ('balazard_martin_v1','https://arxiv.org/pdf/1305.4395v1'),
    ('lee_marmi_petrykiewicz_schindler_v2','https://arxiv.org/pdf/2106.07298v2'),
    ('published_correction','https://link.springer.com/content/pdf/10.1007/s00010-023-01028-y.pdf'),
)

def acquire(item):
    name,url=item
    try:
        request=urllib.request.Request(url,headers={'User-Agent':'rh-autoresearch/1.0'})
        with urllib.request.urlopen(request,timeout=45) as response:
            data=response.read(10*1024*1024+1)
        assert data.startswith(b'%PDF-') and len(data)<=10*1024*1024
        text='\n'.join(page.extract_text() for page in PdfReader(io.BytesIO(data)).pages)
        excerpts=[]
        for pattern in (r'Theorem\s+2\.2',r'Proposition\s+10',r'not\s+in\s+BMO',
                        r'not\s+belong.{0,60}BMO',r'Correction',r'corrected',r'BMO'):
            for m in list(re.finditer(pattern,text,re.IGNORECASE))[:4]:
                excerpts.append({'pattern':pattern,'text':text[max(0,m.start()-170):m.end()+1900]})
        return {'name':name,'url':url,'read':True,'sha256':hashlib.sha256(data).hexdigest(),
                'pdf_bytes':len(data),'extracted_characters':len(text),'excerpts':excerpts,
                'downloaded_pdf_not_retained':True}
    except Exception as exc:
        return {'name':name,'url':url,'read':False,'error_type':type(exc).__name__,'error':str(exc)}

def main():
    with ThreadPoolExecutor(max_workers=len(SOURCES)) as executor:
        results=list(executor.map(acquire,SOURCES))
    out={'scope':'bounded primary-source quotations; no original-pair or Lean claim',
         'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'sources':results}
    (HERE/'literature_probe.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(out,indent=2,ensure_ascii=False))
    assert all(r['read'] for r in results),'one or more primary sources were not read'

if __name__=='__main__':main()
