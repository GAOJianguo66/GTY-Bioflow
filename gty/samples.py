"""Read the single samples sheet without requiring pandas/openpyxl."""
import csv
import re
import zipfile
import posixpath
import xml.etree.ElementTree as ET
from dataclasses import dataclass, asdict
from pathlib import Path

NS = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
ID = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_.-]*$')
COLUMNS = ['sample_id', 'library_id', 'data_type', 'file1', 'file2',
           'strandedness', 'input_stage', 'assembly_group', 'notes', 'sample_code', 'quality_note', 'concentration_ng_ul', 'volume_ul', 'total_ng']

def xlsx_rows(path):
    with zipfile.ZipFile(path) as z:
        shared = []
        if 'xl/sharedStrings.xml' in z.namelist():
            shared = [''.join(x.itertext()) for x in ET.fromstring(z.read(
                'xl/sharedStrings.xml')).findall('s:si', NS)]
        book = ET.fromstring(z.read('xl/workbook.xml'))
        sheet = next((s for s in book.findall('s:sheets/s:sheet', NS)
                      if s.get('name') == 'samples'), None)
        if sheet is None:
            raise ValueError('Excel 必须包含 samples 工作表')
        rid = sheet.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')
        rel = next(r for r in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
                   if r.get('Id') == rid)
        target = rel.get('Target')
        target = target.lstrip('/') if target.startswith('/') else posixpath.normpath('xl/' + target)
        rows = []
        for row in ET.fromstring(z.read(target)).findall('s:sheetData/s:row', NS):
            values = {}
            for cell in row.findall('s:c', NS):
                if cell.find('s:f', NS) is not None:
                    raise ValueError(f'样本表不允许公式: {cell.get("r")}')
                col = re.match(r'[A-Z]+', cell.get('r')).group()
                index = 0
                for ch in col:
                    index = index * 26 + ord(ch) - 64
                v = cell.find('s:v', NS)
                value = v.text or '' if v is not None else ''
                if cell.get('t') == 's':
                    value = shared[int(value)]
                elif cell.get('t') == 'inlineStr':
                    value = ''.join(cell.find('s:is', NS).itertext())
                values[index - 1] = str(value).strip()
            if any(values.values()):
                rows.append((int(row.get('r')), [values.get(i, '') for i in range(max(values) + 1)]))
        return rows

@dataclass
class Sample:
    sample_id: str
    library_id: str
    data_type: str
    file1: str
    file2: str = ''
    strandedness: str = ''
    input_stage: str = ''
    assembly_group: str = ''
    notes: str = ''
    sample_code: str = ''
    quality_note: str = ''
    concentration_ng_ul: str = ''
    volume_ul: str = ''
    total_ng: str = ''

    def paths(self):
        return [Path(p) for p in (self.file1, self.file2) if p]

def load_samples(path, workdir, check_files=False):
    path = Path(path)
    if path.suffix.lower() == '.xlsx':
        rows = xlsx_rows(path)
    elif path.suffix.lower() == '.tsv':
        with path.open(encoding='utf-8-sig', newline='') as f:
            rows = [(i, r) for i, r in enumerate(csv.reader(f, delimiter='\t'), 1) if any(r)]
    else:
        raise ValueError('仅支持 .xlsx 或 .tsv')
    if not rows:
        raise ValueError('空样本表')
    header = rows[0][1]
    if len(set(header)) != len(header) or not set(COLUMNS[:9]) <= set(header) <= set(COLUMNS):
        raise ValueError('必须有原九列，可选列参见 INPUTS.md，列名不能重复')
    result, ids, files = [], set(), {}
    for line, row in rows[1:]:
        if len(row) > len(header):
            raise ValueError(f'第 {line} 行存在额外列')
        data = dict(zip(header, row + [''] * (len(header) - len(row))))
        s = Sample(**data)
        import math
        for key in COLUMNS[11:]:
            val=getattr(s,key)
            if val and (not math.isfinite(float(val)) or float(val)<0):
                raise ValueError(f'{line} {key} 需要非负有限数或留空')
        for name in ['sample_id', 'library_id', 'assembly_group']:
            value = getattr(s, name)
            if (name != 'assembly_group' or value) and (not ID.fullmatch(value) or '..' in value):
                raise ValueError(f'第 {line} 行 {name} 非法: {value}')
        if s.library_id in ids:
            raise ValueError(f'重复 library_id: {s.library_id}')
        ids.add(s.library_id)
        if s.data_type not in {'DNA_PE', 'RNA_PE', 'ONT', 'HIFI'}:
            raise ValueError(f'{s.library_id}: 不支持的数据类型 {s.data_type}')
        if not s.file1 or (s.data_type.endswith('_PE') and not s.file2):
            raise ValueError(f'{s.library_id}: 缺少 reads 路径')
        if s.data_type in {'ONT', 'HIFI'} and s.file2:
            raise ValueError(f'{s.library_id}: 三代数据 file2 应留空')
        if s.input_stage not in {'raw', 'clean', 'non_rrna', 'unknown', ''}:
            raise ValueError(f'{s.library_id}: input_stage 非法')
        if s.input_stage == 'non_rrna' and s.data_type != 'RNA_PE':
            raise ValueError('non_rrna 仅用于 RNA')
        if s.data_type == 'RNA_PE':
            s.strandedness = s.strandedness or 'unknown'
            if s.strandedness not in {'unknown', 'unstranded', 'forward', 'reverse'}:
                raise ValueError(f'{s.library_id}: strandedness 非法')
        elif s.strandedness:
            raise ValueError(f'{s.library_id}: 非 RNA 的 strandedness 应留空')
        if s.assembly_group and s.data_type != 'DNA_PE':
            raise ValueError('assembly_group 仅用于 DNA_PE')
        for key in ['file1', 'file2']:
            p = getattr(s, key)
            if not p:
                continue
            if any(c in p for c in '\n\r\t,'):
                raise ValueError(f'文件路径不能包含换行、制表符或逗号: {p}')
            p = Path(p).expanduser()
            p = (Path(workdir) / p).resolve() if not p.is_absolute() else p.resolve()
            if p in files:
                raise ValueError(f'同一个文件被重复引用: {p} ({files[p]}, {s.library_id})')
            files[p] = s.library_id
            setattr(s, key, str(p))
            if check_files and (not p.is_file() or p.stat().st_size == 0):
                raise ValueError(f'文件不存在或为空: {p}')
        result.append(s)
    if not result:
        raise ValueError('没有数据记录')
    if check_files:
        inodes = {}
        for s in result:
            for p in s.paths():
                st = p.stat()
                key = (st.st_dev, st.st_ino)
                if key in inodes:
                    raise ValueError(f'重复硬链接输入: {p} 与 {inodes[key]}')
                inodes[key] = p
    assign_codes(result)
    return result

def assign_codes(samples):
    codes, used = {}, {}
    for s in samples:
        code = s.sample_code.strip().upper()
        if not code:
            continue
        if not re.fullmatch('[A-Z][A-Z0-9]{1,5}',code):
            raise ValueError('sample_code 需为 2–6 位大写字母与数字，以字母开头')
        if codes.setdefault(s.sample_id,code)!=code or used.setdefault(code,s.sample_id)!=s.sample_id:
            raise ValueError('样品与 sample_code 必须一一对应: '+code)
    i = 0
    for s in samples:
        if s.sample_id not in codes:
            while True:
                code = chr(65+i%26)+str(1+i//26)
                i += 1
                if code not in used:
                    break
            codes[s.sample_id] = code
            used[code] = s.sample_id
        s.sample_code = codes[s.sample_id]

def write_samples(samples, path):
    with Path(path).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter='\t')
        w.writeheader()
        w.writerows(asdict(s) for s in samples)
