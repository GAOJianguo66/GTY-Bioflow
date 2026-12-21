"""Read-only progress report for one run and its companion."""
import argparse
import json
import time
from collections import Counter
from pathlib import Path


def report(base):
    plan=json.loads((base/'reports/plan.json').read_text())['tasks']
    path=base/'reports/scheduler.json'
    failures=json.loads(path.read_text()).get('failed_or_blocked',{}) if path.exists() else {}
    counts=Counter()
    print(base)
    for item in plan:
        name=item['id']
        root=base/'tasks'/name
        path=root/'state.json'
        state=json.loads(path.read_text()) if path.exists() else {}
        status=state.get('status','pending')
        if status=='pending' and failures.get(name)=='上游任务失败':
            status='blocked'
        if status=='success':
            q=root/'quant/quant.sf'
            if not q.exists(): q=root/'quant.sf'
            if state.get('empty_reason') or (q.is_file() and q.stat().st_size<64 and q.read_text().strip()=='#GTY_EMPTY_FASTQ_V1'):
                status='empty'
        counts[status]+=1
        if status in ('running','failed','interrupted'):
            seconds=int(state.get('end',time.time())-state.get('start',time.time()))
            print(status,name,seconds,'s',root/'command.log',state.get('error',''))
    print('  '.join(f'{k}={counts[k]}' for k in ('success','empty','running','pending','blocked','failed','interrupted')))
    return counts


if __name__=='__main__':
    parser=argparse.ArgumentParser(description='按任务状态文件统计，异常断电后 running 可能滞后')
    parser.add_argument('run',type=Path)
    base=parser.parse_args().run.resolve()
    report(base)
    child=base.with_name(base.name+'_contig')
    if (child/'reports/plan.json').is_file(): report(child)
