from pathlib import Path
import yaml
from .samples import ID

ROOT = Path(__file__).resolve().parent.parent
STAGES = ['qc', 'assembly', 'binning', 'mag', 'annotation', 'quant', 'rnaseq']

class UniqueLoader(yaml.SafeLoader):
    pass

def mapping(loader, node, deep=False):
    result = {}
    for key, value in node.value:
        k = loader.construct_object(key, deep=deep)
        if k in result:
            raise ValueError(f'YAML 重复键: {k}')
        result[k] = loader.construct_object(value, deep=deep)
    return result

UniqueLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, mapping)

def read_yaml(path):
    with Path(path).open(encoding='utf-8-sig') as f:
        d = yaml.load(f, Loader=UniqueLoader)
    if not isinstance(d, dict):
        raise ValueError(f'配置必须为映射: {path}')
    return d

def merge(default, incoming, prefix=''):
    out = dict(default)
    for k, v in incoming.items():
        if k not in default:
            raise ValueError(f'未知配置项 {prefix}{k}')
        if isinstance(default[k], dict) and default[k]:
            if not isinstance(v, dict):
                raise ValueError(f'{prefix}{k} 应为映射')
            out[k] = merge(default[k], v, prefix + k + '.')
        else:
            out[k] = v
    return out

def load_config(path, site_path):
    cfg = merge(read_yaml(ROOT/'project/project.yml'), read_yaml(path))
    import math
    activity = cfg['activity']
    if not isinstance(activity['pairs'], dict) or any(not isinstance(k,str) or not isinstance(v,str) for k,v in activity['pairs'].items()):
        raise ValueError('activity.pairs must map RNA library IDs to DNA library IDs')
    threshold = activity['minimum_dna_tpm']
    if type(threshold) not in (int,float) or not math.isfinite(threshold) or threshold < 0:
        raise ValueError('activity.minimum_dna_tpm must be finite and nonnegative')
    site_defaults = read_yaml(ROOT/'config/site.yml')
    site_input = read_yaml(site_path)
    executables = site_input.pop('executables', {})
    site = merge(site_defaults, site_input)
    site['executables'] = dict(site_defaults['executables'], **executables)
    if cfg['schema_version'] != 1:
        raise ValueError('不支持的 schema_version')
    if not isinstance(cfg['run_id'], str) or not ID.fullmatch(cfg['run_id']) or '..' in cfg['run_id']:
        raise ValueError('run_id 必须为安全的单个目录名')
    for k in ['threads', 'memory_gb', 'sort_memory_mb']:
        v = cfg['resources'][k]
        if type(v) is not int or v < 1:
            raise ValueError(f'resources.{k} 必须是正整数')
    if cfg['assembly']['short_read_assembler'] not in {'megahit', 'metaspades'}:
        raise ValueError('二代组装器只能为 megahit / metaspades')
    if cfg['assembly']['ont_mode'] not in {None, 'nano-hq', 'nano-raw', 'nano-corr'}:
        raise ValueError('ont_mode 非法')
    if cfg['annotation']['internal_stop_policy'] not in {'error', 'replace_x'}:
        raise ValueError('internal_stop_policy 非法')
    if cfg['binning']['maxbin_markers'] not in {40, 107}:
        raise ValueError('maxbin_markers 必须为 40 或 107')
    if cfg['polishing']['same_sample_only'] is not True:
        raise ValueError('此版不允许跨样本纠错')
    bool_keys = {'contigs':['enabled'], 'qc':['nanoplot','filtlong'], 'assembly':['coassembly','short_reads','long_reads'],
        'polishing':['enabled'], 'binning':['enabled','metabat2','maxbin2','semibin2'],
        'mag':['taxonomy'], 'annotation':['eggnog','interproscan'], 'quantification':['dna'],
        'rnaseq':['enabled','remove_rrna','salmon'], 'report':['references']}
    for group, keys in bool_keys.items():
        for key in keys:
            if type(cfg[group][key]) is not bool:
                raise ValueError(f'{group}.{key} 必须为 true / false，不要加引号')
    for group,key in [('qc','fastp_min_length'),('qc','long_min_length'),('assembly','min_contig_length'),
                      ('polishing','rounds'),('binning','min_contig_length'),('mag','minimum_length')]:
        if type(cfg[group][key]) is not int or cfg[group][key]<1:
            raise ValueError(f'{group}.{key} 必须为正整数')
    for env in site['environments'].values():
        if not isinstance(env,str) or not (Path(env).is_absolute() or (ID.fullmatch(env) and '..' not in env)):
            raise ValueError('environments 请填写 conda 环境名或绝对 prefix 路径')
    if not isinstance(cfg['rnaseq']['strandedness'],dict):
        raise ValueError('rnaseq.strandedness 必须为 library_id: strand 映射')
    for group, key in [('mag','completeness'),('mag','contamination')]:
        if not 0 <= cfg[group][key] <= 100:
            raise ValueError(f'{group}.{key} 需为 0–100')
    for k in ['primary_ani', 'secondary_ani']:
        if not 0 < cfg['mag'][k] <= 1:
            raise ValueError(f'{k} 需为 0–1')
    if not isinstance(site['databases']['sortmerna'], list):
        raise ValueError('databases.sortmerna 必须为列表')
    for p in [site['databases'][k] for k in ['eggnog','gtdbtk','checkm2']] + site['databases']['sortmerna']:
        if p and not Path(p).is_absolute():
            raise ValueError(f'安装级数据库路径必须为绝对路径: {p}')
    checks={'qc':['keep_unpaired','detect_adapter_for_pe'],'assembly':['spades_only_assembler'],
        'mag':['skip_ani_screen'],'annotation':['interpro_residue','cdhit'],
        'rnaseq':['salmon_gc_bias','salmon_keep_duplicates']}
    for group,keys in checks.items():
        for key in keys:
            if type(cfg[group][key]) is not bool:raise ValueError(f'{group}.{key} must be boolean')
    for group,keys in {'semibin':['threads','epochs','min_len','batch_size'],'binning':['maxbin_min_contig_length'],'rnaseq':['salmon_k','salmon_fld_mean','salmon_fld_sd']}.items():
        for key in keys:
            if type(cfg[group][key]) is not int or cfg[group][key]<1:raise ValueError(f'{group}.{key} must be a positive integer')
    kmers=cfg['assembly']['spades_kmers']
    if not isinstance(kmers,list) or not kmers or any(type(k) is not int or k<1 or k>127 or k%2==0 for k in kmers) or kmers!=sorted(set(kmers)):
        raise ValueError('spades_kmers must be increasing distinct odd integers <=127')
    if cfg['semibin']['mode'] not in {'pretrained','self_supervised'}:raise ValueError('Unknown SemiBin mode')
    if cfg['semibin']['coverage'] not in {'same_sample','all_dna'}:raise ValueError('Unknown SemiBin coverage')
    if cfg['mapping']['preset'] not in {'very-fast','fast','sensitive','very-sensitive'}:raise ValueError('Invalid Bowtie2 preset')
    if cfg['assembly']['megahit_preset'] not in {'meta-sensitive','meta-large'}:raise ValueError('Invalid MEGAHIT preset')
    if cfg['rnaseq']['salmon_k']>31 or cfg['rnaseq']['salmon_k']%2==0:raise ValueError('Salmon k must be odd and <=31')
    if cfg['binning']['min_contig_length']<1500:raise ValueError('MetaBAT2 minimum must be >=1500')
    if not 0<=cfg['quantification']['coverm_min_covered_fraction']<=1:raise ValueError('CoverM coverage fraction outside 0–1')
    for k in ['cdhit_identity','cdhit_coverage']:
        if not 0<cfg['annotation'][k]<=1:raise ValueError('Invalid '+k)
    for key in ['total_threads', 'total_memory_gb', 'max_tasks']:
        if type(cfg['scheduler'][key]) is not int or cfg['scheduler'][key] < 1:
            raise ValueError('scheduler.'+key+' 必须为正整数')
    if not cfg['rnaseq']['salmon']:
        raise ValueError('GTY Bioflow requires Salmon quantification')
    for name, profile in cfg.get('task_resources', {}).items():
        if name not in {'salmon', 'rrna', 'eggnog', 'interproscan'}:
            raise ValueError('Unsupported resource profile '+name)
        for key in ['threads', 'memory_gb']:
            if type(profile[key]) is not int or profile[key] < 1:
                raise ValueError('Invalid task resource '+name+'.'+key)
    return cfg, site
