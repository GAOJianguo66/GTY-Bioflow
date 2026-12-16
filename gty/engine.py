"""Sequential, argv-only execution. Each task owns its output directory."""
import dataclasses
import glob
import hashlib
import json
import os
import shlex
import signal
import subprocess
import sys
import time
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from dataclasses import dataclass, field
from pathlib import Path
from .config import ROOT

@dataclass
class Pattern:
    value: str

@dataclass
class OptionalReads:
    flag: str
    paths: list

@dataclass
class Command:
    argv: list
    tool: str = ''
    env: str = ''
    stdout: str = ''
    variables: dict = field(default_factory=dict)
    empty_inputs: list = field(default_factory=list)
    empty_reference: str = ''
    empty_outputs: list = field(default_factory=list)
    empty_argv: list = field(default_factory=list)

def serial(obj):
    if isinstance(obj, Path):
        return str(obj)
    if dataclasses.is_dataclass(obj):
        return dataclasses.asdict(obj)
    raise TypeError(type(obj).__name__)

def digest(obj):
    return hashlib.sha256(json.dumps(obj, default=serial, sort_keys=True).encode()).hexdigest()

def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(data, ensure_ascii=False, indent=2, default=serial), encoding='utf-8')
    temp.replace(path)

def fingerprint(paths):
    result = []
    for item in paths:
        candidates = sorted(glob.glob(item.value)) if isinstance(item, Pattern) else [str(item)]
        if not candidates and isinstance(item, Pattern) and Path(item.value).name == 'bin.*.fa':
            marker = Path(item.value).with_name('zero_bins.json')
            if marker.is_file() and json.loads(marker.read_text()).get('reason') == 'metabat_zero_bins':
                candidates = [str(marker)]
        if not candidates:
            raise ValueError(f'缺少匹配输入/输出: {item}')
        for candidate in candidates:
            p = Path(candidate)
            if not p.exists():
                raise ValueError(f'缺少输入/输出: {p}')
            subs = sorted(x for x in p.rglob('*') if x.is_file()) if p.is_dir() else [p]
            if not subs:
                raise ValueError(f'目录中没有文件: {p}')
            for sub in subs:
                s = sub.stat()
                result.append([str(sub.resolve()), s.st_size, s.st_mtime_ns])
    return result

class Engine:
    def __init__(self, workdir, cfg, site, execute=False, retry=False, defer=False):
        self.workdir = Path(workdir).resolve()
        if any(ch in str(self.workdir) for ch in '\r\n\t,'):
            raise ValueError('工作目录路径不能包含逗号、换行或制表符')
        self.cfg, self.site = cfg, site
        output = (self.workdir / cfg['output_dir']).resolve()
        if output == self.workdir or not output.is_relative_to(self.workdir):
            raise ValueError('output_dir 必须位于项目工作目录的子目录中')
        if output.is_relative_to(ROOT) or self.workdir == ROOT:
            raise ValueError('软件安装目录与项目工作目录必须分开')
        self.base = output / cfg['run_id']
        self.execute, self.retry, self.defer = execute, retry, defer
        self.plan, self.ids, self.warnings = [], set(), []
        self.cancel = threading.Event()
        self.code_hash = digest([(p.name, hashlib.sha256(p.read_bytes()).hexdigest())
                                 for p in sorted((ROOT/'gty').glob('*.py'))])

    def directory(self, task):
        return self.base / 'tasks' / task

    def cmd(self, role, tool, *args, stdout='', variables=None):
        exe = self.site['executables'].get(tool, tool)
        env = self.site['environments'][role]
        argv = [self.site['conda'], 'run', '--no-capture-output', ('-p' if Path(env).is_absolute() else '-n'), env, exe, *args]
        return Command(argv, tool, env, str(stdout) if stdout else '', variables or {})

    def internal(self, operation, *args):
        return Command([sys.executable, str(ROOT/'gty/helpers.py'), operation, *args])

    def note(self, message):
        self.warnings.append(message)
        print('NOTE:', message, flush=True)

    def expand(self, argv):
        result = []
        for arg in argv:
            if isinstance(arg, OptionalReads):
                from .helpers import fastq_records
                paths = [str(p) for p in arg.paths if next(fastq_records(p), None) is not None]
                if paths: result.extend([arg.flag, ",".join(paths)])
            elif isinstance(arg, Pattern):
                found = sorted(glob.glob(arg.value))
                if not found:
                    raise ValueError(f'命令没有匹配到文件: {arg.value}')
                result.extend(found)
            else:
                result.append(str(arg))
        return result

    def task(self, name, commands, outputs, inputs=(), description=''):
        if name in self.ids:
            raise ValueError(f'重复任务 ID: {name}')
        self.ids.add(name)
        # commands is a list of pipelines; a one-command pipeline is ordinary execution.
        record = {'id': name, 'description': description, 'commands': commands,
                  'inputs': list(inputs), 'outputs': list(outputs)}
        profile = self.cfg.get('task_resources', {}).get(name.split('_')[0], {})
        record['cpu'] = profile.get('threads', self.cfg['resources']['threads'])
        record['memory_gb'] = profile.get('memory_gb', self.cfg['resources']['memory_gb'])
        self.plan.append(record)
        if self.execute and not self.defer:
            self.execute_task(record)
        return

    def execute_task(self, record):
        name = record['id']
        commands, outputs, inputs = record['commands'], record['outputs'], record['inputs']
        root = self.directory(name)
        state = root/'state.json'
        signatures = fingerprint(inputs) if inputs else []
        signature_record = {k:v for k,v in record.items() if k != 'description'}
        signature = digest({'record': signature_record, 'inputs': signatures, 'code': self.code_hash})
        if state.exists():
            previous = json.loads(state.read_text())
            if previous.get('status') == 'success':
                if previous.get('signature') != signature:
                    raise ValueError(f'{name}: 命令、输入或软件包代码已变更；请使用新的 run_id，避免混用旧结果')
                if previous['output_fingerprint'] != fingerprint(outputs):
                    raise ValueError(f'{name}: 输出已变化；请使用新的 run_id')
                print('SKIP', name, flush=True)
                return
        if root.exists() and any(root.iterdir()):
            if not self.retry:
                raise ValueError(f'{name}: 存在未完成结果。检查日志后用 --retry-failed 归档重试')
            archive = self.base/'failed_archive'/f'{name}.{time.time_ns()}'
            archive.parent.mkdir(parents=True, exist_ok=True)
            root.rename(archive)
        root.mkdir(parents=True, exist_ok=True)
        for p in outputs:
            # Only file parents; external tools generally require their own output dir absent.
            if not isinstance(p, Pattern):
                pp = Path(p)
                if not pp.resolve().is_relative_to(root.resolve()):
                    raise ValueError(f'任务越界写入: {pp}')
        temp_context = tempfile.TemporaryDirectory(prefix='gty_', dir='/tmp')
        temp = Path(temp_context.name)
        actual = dict(record, signature=signature, status='running', start=time.time(),
                      executed_commands=[])
        atomic_json(state, actual)
        print('RUN ', name, flush=True)
        try:
            with (root/'command.log').open('a', encoding='utf-8') as log:
                for pipe in commands:
                    self.pipeline(pipe, root, temp, log, actual)
            fp = fingerprint(outputs)
            # Empty files are allowed (e.g. zero annotation hits); helpers validate sequence outputs.
            actual.update(status='success', end=time.time(), output_fingerprint=fp)
            atomic_json(state, actual)
        except BaseException as exc:
            actual.update(status='interrupted' if isinstance(exc,KeyboardInterrupt) else 'failed', end=time.time(), error=str(exc), failed_command=actual['executed_commands'][-1] if actual['executed_commands'] else None)
            atomic_json(state, actual)
            raise
        finally:
            temp_context.cleanup()

    def run_pending(self):
        if not self.execute:
            return
        dependencies = {}
        for task in self.plan:
            dependencies[task['id']] = set()
            for item in task['inputs']:
                value = Path(item.value if isinstance(item, Pattern) else item)
                for parent in self.plan:
                    if parent['id'] != task['id'] and value.is_relative_to(self.directory(parent['id'])):
                        dependencies[task['id']].add(parent['id'])
        pending = {t['id']: t for t in self.plan}
        done, failed, active = set(), {}, {}
        limits = self.cfg['scheduler']
        budget = limits['total_threads']
        workers = limits['max_tasks']
        reserved = self.cfg['resources']['threads']
        if reserved > budget:
            raise ValueError('单任务 threads 超过 scheduler.total_threads')
        if self.cfg['resources']['memory_gb'] > limits['total_memory_gb']:
            raise ValueError('单任务 memory_gb 超过总内存预算')
        workers = min(workers, limits['total_memory_gb']//self.cfg['resources']['memory_gb'])
        for task in self.plan:
            if task['cpu'] > budget or task['memory_gb'] > limits['total_memory_gb']:
                raise ValueError('任务资源超过总预算: '+task['id'])
        pool = ThreadPoolExecutor(max_workers=limits['max_tasks'])
        try:
            while pending or active:
                ordered = sorted(pending, key=lambda name: (2 if name in {'eggnog', 'interproscan', 'gtdbtk'} else 0 if name.startswith(('rrna_', 'rna_stats_')) else 1))
                for name in ordered:
                    if dependencies[name] & failed.keys():
                        failed[name] = '上游任务失败'
                        del pending[name]
                        continue
                    if dependencies[name] <= done and len(active) < limits['max_tasks'] and sum(t['cpu'] for t in self.plan if t['id'] in active.values())+pending[name]['cpu'] <= budget and sum(t['memory_gb'] for t in self.plan if t['id'] in active.values())+pending[name]['memory_gb'] <= limits['total_memory_gb']:
                        task = pending.pop(name)
                        active[pool.submit(self.execute_task, task)] = name
                if not active:
                    if any(dependencies[n] & failed.keys() for n in pending):
                        continue
                    if pending:
                        raise ValueError('任务依赖环或缺少依赖: '+','.join(pending))
                    break
                completed, _ = wait(active, return_when=FIRST_COMPLETED)
                for future in completed:
                    name = active.pop(future)
                    try:
                        future.result()
                        done.add(name)
                    except Exception as exc:
                        failed[name] = str(exc)
                        print('FAILED', name, str(exc), flush=True)
            atomic_json(self.base/'reports/scheduler.json', {'completed': sorted(done), 'failed_or_blocked': failed})
            if failed:
                raise RuntimeError('任务失败或被阻止: '+','.join(failed))
        finally:
            self.cancel.set()
            pool.shutdown(wait=True, cancel_futures=True)

    def pipeline(self, commands, cwd, temp, log, record):
        processes, handles = [], []
        prev = None
        try:
            for i, command in enumerate(commands):
                argv = self.expand(command.argv)
                executed_tool,executed_env=command.tool,command.env
                if len(commands)==1 and executed_tool=='DAS_Tool':
                    from .empty_bins import select_tables
                    if not select_tables(argv,cwd,record):
                        log.write('No candidate tables. DAS Tool not invoked.\n')
                        return
                if command.empty_inputs:
                    from .helpers import fastq_records
                    if all(next(fastq_records(p), None) is None for p in command.empty_inputs):
                        executed_tool,executed_env="",""
                        if command.empty_argv:
                            argv=list(map(str,command.empty_argv))
                        elif command.empty_reference:
                            argv = [sys.executable, str(ROOT/'gty/helpers.py'), 'empty_sam', command.empty_reference]
                        elif command.empty_outputs:
                            argv = [sys.executable, str(ROOT/'gty/helpers.py'), 'empty_files', *map(str, command.empty_outputs)]
                        else:
                            raise ValueError('Empty input requires an explicit output policy')
                record['executed_commands'].append({'argv': argv, 'tool': executed_tool,
                    'env': executed_env, 'variables': command.variables, 'stdout': command.stdout})
                log.write('$ ' + shlex.join(argv) + '\n')
                log.flush()
                env = os.environ.copy()
                env.update({'TMPDIR': str(temp), 'TMP': str(temp), 'TEMP': str(temp),
                            'MPLCONFIGDIR': str(temp/'mpl'), 'XDG_CACHE_HOME': str(temp/'cache'),
                            'PYTHONPYCACHEPREFIX': str(temp/'pycache')})
                env.update({k: str(v) for k, v in command.variables.items()})
                if i < len(commands) - 1:
                    if command.stdout:
                        raise ValueError('管道中间命令不允许 stdout 文件')
                    output = subprocess.PIPE
                elif command.stdout:
                    output = open(command.stdout, 'wb')
                    handles.append(output)
                else:
                    output = log
                p = subprocess.Popen(argv, stdin=prev, stdout=output, stderr=log,
                                     cwd=cwd, env=env, start_new_session=True)
                if prev is not None:
                    prev.close()
                prev = p.stdout
                processes.append(p)
            while any(p.poll() is None for p in processes):
                if self.cancel.wait(0.2):
                    raise RuntimeError('运行已中断')
            codes = [p.returncode for p in processes]
            if len(commands)==1 and executed_tool in {'metabat2','DAS_Tool'}:
                from .empty_bins import recognized
                log.flush()
                if recognized(executed_tool,codes[0],cwd,argv,record):
                    log.write('GTY EMPTY: '+record['empty_reason']+'\n')
                    return
            if any(c != 0 for c in codes):
                raise RuntimeError(f'命令失败，退出码 {codes}；见 {cwd}/command.log')
        finally:
            if prev is not None:
                prev.close()
            for p in processes:
                if p.poll() is None:
                    os.killpg(p.pid, signal.SIGTERM)
                    try:
                        p.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(p.pid, signal.SIGKILL)
                        p.wait()
            for h in handles:
                h.close()

    def save_plan(self):
        target = self.base/'reports'
        target.mkdir(parents=True, exist_ok=True)
        atomic_json(target/'plan.json', {'tasks': self.plan, 'notes': self.warnings})
        with (target/'plan.txt').open('w', encoding='utf-8') as f:
            for t in self.plan:
                f.write(f'\n[{t["id"]}] {t["description"]}\n')
                for pipeline in t['commands']:
                    parts = []
                    for c in pipeline:
                        args = [f'<glob:{a.value}>' if isinstance(a, Pattern) else str(a) for a in c.argv]
                        parts.append(shlex.join(args) + (f' > {shlex.quote(c.stdout)}' if c.stdout else ''))
                    f.write(' | '.join(parts) + '\n')
            for note in self.warnings:
                f.write('\nNOTE: ' + note + '\n')
        return target/'plan.txt'
