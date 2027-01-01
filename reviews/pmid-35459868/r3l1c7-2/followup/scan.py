"""Use python scan.py SOURCE_DIR. Numeric scan reads XML and never launches Excel."""
from pathlib import Path
from collections import Counter,defaultdict
from xml.etree import ElementTree as ET
from openpyxl.utils import get_column_letter as col,coordinate_to_tuple as coord
import csv,hashlib,zipfile,sys,math,posixpath,struct,itertools,re
from decimal import Decimal
base=Path(sys.argv[1])
out=Path(__file__).resolve().parent
def write(name,rows):
    with (out/(name+'.tsv')).open('w',encoding='utf8',newline='') as f:
        csv.writer(f,delimiter='\t',lineterminator='\n').writerows([*r[:-1], "NA" if r[-1] in ("",None) else r[-1]] for r in rows)
def addr(i,j):return col(j)+str(i)
def hidden(c):return c.get('hidden') in ['1','true']
def entropy(c):return -sum((v/sum(c.values()))*math.log2(v/sum(c.values())) for v in c.values()) if c else ''
def read(p):
    z=zipfile.ZipFile(p)
    rel={r.get('Id'):posixpath.normpath(posixpath.join('xl',r.get('Target'))).lstrip('/') for r in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
    for s in ET.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet'):
        x=ET.fromstring(z.read(rel[s.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')]))
        raw={coord(c.get('r')):c.findtext('{*}v') for c in x.iterfind('.//{*}c') if c.get('t','n')=='n' and c.findtext('{*}v')}
        yield s.get('name'),raw,[s.get('state','visible'),sum(hidden(r) for r in x.iterfind('.//{*}row')),sum(int(r.get('max'))-int(r.get('min'))+1 for r in x.iterfind('.//{*}col') if hidden(r)),len(x.findall('.//{*}f')),int('xl/calcChain.xml' in z.namelist())]
def scan():
    main=next(base.rglob('41467_2022_29905_MOESM4_ESM.xlsx'))
    books=[main]+sorted(p for p in base.glob('*.xlsx') if p.name.startswith(('41467_2021_21841_MOESM8_', '41467_2023_39401_MOESM4_', '41467_2023_44412_MOESM5_','41586_2021_3539_')))
    inventory=[['source','file','sha256','bytes']]
    tabs=[['source','sheet','numeric_cells','state','hidden_rows','hidden_cols','formulas','calcChain','vertical_ratios','H_vertical_bits','horizontal_ratios','H_horizontal_bits']]
    hits=[['source','sheet','direction','first_pair','last_pair','n','kind','value','matches','H_ratio_bits','distinct_first_values','distinct_second_values','min_first','max_first']]
    rawrows=[['sheet','cell','v','float_minimal','places','difference_from_5_decimals']]
    repeats=[['source','sheet','direction','start','stop','type','value','steps']]
    for p in books:
        key=re.search(r'_(\d+)_MOESM(\d+)',p.name)
        key=key[1]+'.'+key[2]
        inventory.append([key,p.name,hashlib.sha256(p.read_bytes()).hexdigest(),p.stat().st_size])
        for title,raw,info in read(p):
            vals={k:float(v) for k,v in raw.items()}
            if p==main:
                for a,b in raw.items():
                    x=Decimal(b);rawrows.append([title,addr(*a),b,str(float(b)),max(0,-Decimal(str(float(b))).as_tuple().exponent),str(x-x.quantize(Decimal('.00001')))])
            row=[key,title,len(vals),*info]
            for dr,dc,d in [(1,0,'down'),(0,1,'right')]:
                pairs=defaultdict(list);lines=defaultdict(list)
                for i,j in sorted(vals):
                    a,b=vals[i,j],vals.get((i+dr,j+dc),0)
                    if not (a>0 and b>0):continue
                    mant=lambda n:struct.unpack('>Q',struct.pack('>d',n))[0]&((1<<52)-1)
                    z=(round(b/a,6),round(b-a,7),mant(b)-mant(a),round((b-a)%1,6)%1,a,b,(i,j))
                    pairs[i if dr else j].append(z);lines[j if dr else i].append(z)
                totals=Counter(z[0] for l in pairs.values() for z in l)
                row.extend([sum(totals.values()),entropy(totals)])
                for group in pairs.values():
                    for _,itr in itertools.groupby(enumerate(group),lambda v:v[1][-1][dr]-v[0]):
                        l=[t[1] for t in itr]
                        if len(l)<4:continue
                        h=entropy(Counter(q[0] for q in l))
                        for k,kind in enumerate(['ratio','difference','binary_fraction_delta','fractional_delta']):
                            for value,count in Counter(z[k] for z in l).most_common():
                                if count<4:break
                                if kind=="ratio" and value==0:continue
                                part=[v for v in l if v[k]==value]
                                a,b=[set(z[c] for z in part) for c in (4,5)]
                                if min(len(a),len(b))<3:continue
                                def pair(x):
                                    i,j=x[-1];return addr(i,j)+'-'+addr(i+dr,j+dc)
                                hits.append([key,title,d,pair(part[0]),pair(part[-1]),len(l),kind,value,count,h,len(a),len(b),min(a),max(a)])
                for group in lines.values():
                    for k,kind in enumerate(['ratio','difference','binary_fraction_delta','fractional_delta']):
                        for (value,gap),itr in itertools.groupby(enumerate(group),lambda v:(v[1][k],v[1][-1][dc]-v[0])):
                            l=[t[1] for t in itr]
                            if len(l)<3 or len(set(t[4] for t in l))<3:continue
                            i,j=l[-1][-1];repeats.append([key,title,d,addr(*l[0][-1]),addr(i+dr,j+dc),kind,value,len(l)])
            tabs.append(row)
    with zipfile.ZipFile(main) as z:
        write('properties',[['property','value']]+[[t.tag.split('}')[-1],t.text] for t in ET.fromstring(z.read('docProps/core.xml'))])
    for n,x in [('manifest',inventory),('sheets',tabs),('raw_xml',rawrows),('patterns',hits),('runs',repeats)]:write(n,x)
    print('files, sheets, main cells',len(books),len(tabs)-1,len(rawrows)-1)
    for r in hits[1:]:
        if r[6]=='ratio' and r[7]!=1: print(*r[:9])
    for r in repeats[1:]:
        if r[5]=='ratio':print(*r)
if __name__=='__main__':scan()
