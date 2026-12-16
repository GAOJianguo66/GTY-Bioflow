"""Handle two explicit empty outcomes without accepting missing results generally."""
import json
import re
from pathlib import Path


def mark(folder, record, reason, code):
    folder.mkdir(exist_ok=True)
    if any(folder.iterdir()):
        raise ValueError('Contradictory empty bin result: '+str(folder))
    record.update(empty_reason=reason, tool_exit=code)
    (folder/'zero_bins.json').write_text(json.dumps({'reason':reason,'exit':code})+'\n')


def select_tables(argv, cwd, record):
    i, j = argv.index('-i', 6)+1, argv.index('-l', 6)+1
    kept = []
    for table, label in zip(argv[i].split(','), argv[j].split(','), strict=True):
        p = Path(table)
        if p.stat().st_size:
            kept.append((table, label))
        else:
            origin = p.parent.parent/p.parent.name.removeprefix('table_')
            if label != 'metabat2' or not (origin/'zero_bins.json').is_file():
                raise ValueError('Unexplained empty bin table: '+table)
            record.setdefault('omitted_inputs', []).append(table)
    if not kept:
        mark(cwd/'DASTool_DASTool_bins',record,'no_candidate_tables',None)
        return False
    argv[i], argv[j] = (','.join(values) for values in zip(*kept))
    return True


def recognized(tool, code, cwd, argv, record):
    log = (cwd/'command.log').read_text(errors='replace')
    if tool == 'metabat2' and code == 0 and not list(cwd.glob('bin.*.fa')):
        if re.search(r'(?m)^0 bins \(0 bases in total\) formed\.\s*\[[\d:]+\] Finished\s*\Z', log):
            if any(re.match(r'(?i)^\s*(error|fatal)', line) for line in log.splitlines()):
                return False
            record.update(empty_reason='metabat_zero_bins',tool_exit=0)
            (cwd/'zero_bins.json').write_text('{"reason":"metabat_zero_bins","exit":0}\n')
            return True
    if tool == 'DAS_Tool' and code == 1:
        errors = [line.strip() for line in log.splitlines()
                  if re.match(r'(?i)^\s*(error|fatal|traceback|killed|segmentation fault)',line)
                  and not line.startswith('ERROR conda.cli.main_run:execute')]
        if len(errors) != 1 or 'Execution halted' not in log.splitlines():
            return False
        m = re.fullmatch(r'Error:\s+No bins with bin-score >([0-9.]+) found\.(?: Adjust score_threshold to report bins with lower quality\.)?',errors[0])
        if m and float(m[1]) == float(argv[argv.index('--score_threshold')+1]):
            mark(cwd/'DASTool_DASTool_bins',record,'das_no_passing_bins',code)
            return True
    return False
