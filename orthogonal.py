"""Rebuild paired NACC2 estimates from the three pinned RNA-seq series and verify original dyes."""
import argparse
import time
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path
from reproduce import download, require, SERIES

ROOT=Path(__file__).resolve().parent
GENE='ENSG00000148411'
SIZES={'GSE130078':23,'GSE149609':10,'GSE213565':10}

def files(rows,folder):
    folder.mkdir(exist_ok=True, parents=True)
    def fetch(pair):
        url,sha=pair
        require(url.startswith('https://ftp.ncbi.nlm.nih.gov/geo/'), 'Unexpected data host')
        f=folder/url.split('/')[-1]
        for attempt in range(4):
            try:
                download(url,f)
                break
            except OSError:
                if attempt==3: raise
                time.sleep(2**(attempt+1))
        with f.open('rb') as src:
            require(hashlib.file_digest(src,'sha256').hexdigest()==sha, f'Changed GEO file {f.name}')

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch, sorted({(r['url'],r['sha256']) for r in rows})))

def abundance(row,folder):
    path=folder/row['url'].split('/')[-1]
    with gzip.open(path,'rt') as src:
        reader=csv.reader(src,delimiter='\t')
        header=next(reader)
        values=[]
        total=0
        if row['series']=='GSE130078':
            require(header==['Gene_id','Assigned_count'],'Unrecognized count table')
            for gene,num in reader:
                if gene.startswith('ENSG'):
                    value=int(num)
                    require(value>=0, 'Invalid count')
                    total+=value
                    if gene.split('.')[0]==GENE:
                        values.append(value)
            require(total>0,'Empty library')
            values=[1e6*v/total for v in values]
        elif row['series']=='GSE149609':
            require(header[0]=='gene_id' and header.count('TPM')==1,'Unrecognized TPM table')
            values=[float(r[header.index('TPM')]) for r in reader if r[0] in ('NACC2_NACC2','NACC2')]
        else:
            require(header[0]=='ID' and header.count(row['title'])==1, 'Check FPKM columns')
            values=[float(r[header.index(row['title'])]) for r in reader if r[0].split('.')[0]==GENE]
    require(len(values)==1 and math.isfinite(values[0]) and values[0]>=0, 'No unique valid NACC2 value')
    return values[0]

def summarize(pairs):
    n=len(pairs)
    diff=lambda a: sorted(math.log2((r['T']+a)/(r['N']+a)) for r in pairs.values())
    v=diff(1)
    k=max(i for i in range(1,n+1) if 2*sum(math.comb(n,j) for j in range(i))/2**n<=.05/3)
    lo,hi=v[k-1],v[-k]
    verdict='supported' if hi<-.50 else 'weakened' if lo>-.50 else 'inconclusive'
    double_zero=sum(r['T']==r['N']==0 for r in pairs.values())
    if double_zero>n/2:
        verdict='inconclusive'
    return dict(pairs=n,lower=sum(x<0 for x in v),higher=sum(x>0 for x in v),ties=v.count(0),
                zero_both=double_zero,k=k,median=round(statistics.median(v),6),
                interval=[round(lo,6),round(hi,6)],plus_point_one=round(statistics.median(diff(.1)),6),
                margin_verdict=verdict)

def dyes(folder, matrix=None):
    result={}
    for series,(url,sha,n) in SERIES.items():
        path=matrix if series=='GSE53624' and matrix else folder/url.split('/')[-1]
        download(url,path)
        with path.open('rb') as f:
            require(hashlib.file_digest(f,'sha256').hexdigest()==sha, 'Array matrix changed')
        with gzip.open(path,'rt') as f:
            fields={}
            for row in csv.reader(f,delimiter='\t'):
                if not row: continue
                if row[0]=='!series_matrix_table_begin':
                    break
                fields[row[0]]=row[1:]
        assignments=list(zip(fields['!Sample_title'],fields['!Sample_label_ch1'],strict=True))
        counts={tissue+'_'+dye:sum(t.startswith(tissue+' tissue from patient ') and d==dye for t,d in assignments)
                for tissue in ('cancer','normal') for dye in ('Cy3','Cy5')}
        require(counts['cancer_Cy5']==counts['normal_Cy3']==n and len(assignments)==2*n,'Tissue and dye mismatch')
        result[series]=counts
    return result

def validate_labels(rows):
    seen = set()
    for r in rows:
        study, donor, side, sample = (r[k] for k in ("series", "donor", "tissue", "sample"))
        require(study in SIZES and side in {"T", "N"} and donor.isdigit(), "Invalid RNA roster entry")
        require((study, donor, side) not in seen, "Duplicate donor and tissue")
        seen.add((study, donor, side))
        if study == "GSE130078":
            title = "Patient_" + donor + ("_normal" if side == "N" else "_cancer")
            filename = sample + "_" + title + ".assigned_count.txt.gz"
        elif study == "GSE149609":
            title = ("normal " if side == "N" else "Tumor ") + side + donor + " RNA-Seq"
            filename = sample + "_" + side + donor + "_GeneExp.txt.gz"
        else:
            title = "ESCA" + donor + side
            filename = "GSE213565_All_exp_FPKM.txt.gz"
        require(r["title"] == title and r["url"].endswith("/" + filename),
                "RNA tissue title or source file mismatch")


def roster():
    source = ROOT / "rna-roster.tsv"
    raw = source.read_bytes().replace(b"\r\n", b"\n")
    require(hashlib.sha256(raw).hexdigest() ==
            "ce40dd7e2ac1c461409a6c4c8b1aa7b3b9b7219fa0621047ce5ea35da46a3908",
            "RNA roster changed")
    rows = list(csv.DictReader(raw.decode().splitlines(), delimiter="\t"))
    validate_labels(rows)
    require(len({r['sample'] for r in rows})==len(rows)==2*sum(SIZES.values()),'Duplicate or missing samples')
    return rows


def run(folder, array_folder, *, out=ROOT / "output", matrix=None, progress=None):
    rows = roster()
    files(rows,folder)
    paired={k:defaultdict(dict) for k in SIZES}
    for index, row in enumerate(rows, 1):
        pair=paired[row['series']][row['donor']]
        require(row['tissue'] not in pair,'Duplicate tissue')
        pair[row['tissue']]=abundance(row,folder)
        if progress:
            progress.update(index / len(rows), f"{index}/{len(rows)} RNA samples")
    for key,groups in paired.items():
        require(len(groups)==SIZES[key] and all(set(r)=={'T','N'} for r in groups.values()),key)
    out.mkdir(exist_ok=True)
    (out/'paired-rna.json').write_text(json.dumps(paired,indent=2))
    record={'labels':dyes(array_folder, matrix),'rna':{key:summarize(groups) for key,groups in paired.items()}}
    (out/'orthogonal.json').write_bytes((json.dumps(record,indent=2)+'\n').encode())
    return record

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--rna',type=Path,default=ROOT/'output'/'rna')
    parser.add_argument('--arrays',type=Path,default=ROOT/'output')
    args=parser.parse_args()
    import receipt
    record = run(args.rna, args.arrays)
    receipt.compare(record, receipt.load(ROOT / 'docs/orthogonal.json'))
    print(json.dumps(record['rna']))
