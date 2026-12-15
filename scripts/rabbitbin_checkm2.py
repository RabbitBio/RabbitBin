#!/usr/bin/env python3
"""Predict completeness and contamination from bin FASTAs.

RabbitBin prepares features and uses the installed CheckM2 1.1.0 models
for inference. See docs/checkm2.md for dependencies and verification.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
import platform
from pathlib import Path
import queue
import shutil
import subprocess
import sys
import threading
import time


def log(message):
    print('[checkm2] ' + message, file=sys.stderr, flush=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path, value):
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n')
    tmp.replace(path)


def parser():
    p = argparse.ArgumentParser(description=__doc__, prog='rabbitbin checkm2', allow_abbrev=False)
    p.add_argument('-i', '--input', nargs='+', required=True, help='One bin directory or a list of FASTA files')
    p.add_argument('-o', '--output-directory', '--output_directory', required=True,
                   help='New directory for quality_report.tsv and intermediates')
    p.add_argument('-x', '--extension', default='.fna', help='Directory input suffix (default: fna, use fa for RabbitBin)')
    p.add_argument('-t', '--threads', type=int, default=1, help='CPU threads (default: 1, as in CheckM2)')
    p.add_argument('--database_path', '--database-path', help='DIAMOND .dmnd file (default: CHECKM2DB or CheckM2 configuration)')
    p.add_argument('--python', help='Python interpreter in a CheckM2 1.1.0 environment')
    p.add_argument('--prodigal', help='Prodigal executable (default: active Python environment/PATH)')
    p.add_argument('--diamond', help='DIAMOND executable (default: active Python environment/PATH)')
    p.add_argument('--diamond-jobs', type=int, default=0,
                   help='Concurrent DIAMOND batches; 0 selects one job per 24 available CPUs')
    p.add_argument('--genes', action='store_true', help='Read protein FASTAs and skip Prodigal')
    p.add_argument('--ttable', type=int, help='Override automatic translation table selection')
    modes = p.add_mutually_exclusive_group()
    for mode in ('general', 'specific', 'allmodels'):
        modes.add_argument('--' + mode, action='store_true')
    p.add_argument('--lowmem', action='store_true', help='Use the CheckM2 low-memory DIAMOND block size')
    p.add_argument('--tmpdir', help='Parent directory for temporary DIAMOND files')
    p.add_argument('--force', action='store_true', help='Replace only an output owned by this workflow')
    p.add_argument('--resume', action='store_true', help='Reuse verified intermediates from this workflow')
    p.add_argument('--stdout', action='store_true')
    p.add_argument('--remove_intermediates', '--remove-intermediates', action='store_true')
    p.add_argument('--dbg_cos', action='store_true')
    p.add_argument('--dbg_vectors', action='store_true')
    p.add_argument('--native-exe', required=True, help=argparse.SUPPRESS)
    return p


def executable(explicit, name):
    candidate = explicit or str(Path(sys.executable).parent / name)
    found = shutil.which(candidate) or (shutil.which(name) if not explicit else None)
    if not found:
        raise ValueError('Cannot find {}. Use --{} or activate its environment.'.format(name, name))
    return str(Path(found).resolve())


# Verified reference binaries of the CheckM2 1.1.0 Bioconda environment.
REFERENCE_BINARIES = {
    'prodigal': 'b595f2855e7407dc4a2e3b6aa60704ab6478170630327d41802f9a64491a9e16',
    'diamond': 'b2bc7ab07c76d22e3889016213262fc3def1a812b354d1cc233148d27213daee',
}


def tuned_executable(args, name, reference, previous):
    if getattr(args, name) or sys.platform != 'linux' or platform.machine() != 'x86_64':
        return reference
    if name == 'prodigal' and args.ttable not in (None, 4, 11):
        return reference
    if previous and reference in previous.get('fingerprint', {}).get('executables_sha256', {}):
        return reference
    bindir = Path(args.native_exe).resolve().parent
    locations = (bindir / 'checkm2_helpers', bindir.parent / 'libexec/rabbitbin/checkm2')
    for directory in locations:
        info = directory / 'manifest.json'
        if not info.is_file():
            continue
        manifest = json.loads(info.read_text())
        if manifest.get('schema') != 1 or name not in manifest.get('helpers', {}):
            continue
        if sha256(reference) != REFERENCE_BINARIES[name]:
            return reference
        if name == 'diamond':
            flags = next((l.split()[2:] for l in Path('/proc/cpuinfo').read_text().splitlines()
                          if l.startswith('flags')), [])
            required = {'avx2', 'bmi1', 'bmi2', 'f16c', 'movbe', 'popcnt'}
            if not required.issubset(flags) or not {'abm', 'lzcnt'}.intersection(flags):
                return reference
        expected = manifest['helpers'][name]
        if len(expected) != 64 or any(c not in '0123456789abcdef' for c in expected):
            raise ValueError('Invalid helper digest in ' + str(info))
        candidate = directory / (name + '-' + expected)
        if not candidate.is_file() or sha256(candidate) != expected:
            raise ValueError('CheckM2 helper installation is incomplete or damaged: ' + str(candidate))
        log('Using optimized ' + name + ' ' + expected[:12])
        return str(candidate)
    return reference


def search_cpu_sets(cpus, counts):
    """Place a search on one NUMA node when the available cores permit it."""
    by_node = {}
    node_of = {}
    for cpu in cpus:
        directory = Path('/sys/devices/system/cpu/cpu{}'.format(cpu))
        node = next((p.name for p in directory.glob('node[0-9]*')), '')
        node_of[cpu] = node
        by_node.setdefault(node, []).append(cpu)
    result = [[] for _ in counts]
    for i in sorted(range(len(counts)), key=lambda i: -counts[i]):
        while len(result[i]) < counts[i] and by_node:
            need = counts[i] - len(result[i])
            fits = [node for node, cores in by_node.items() if len(cores) >= need]
            if fits:
                node = min(fits, key=lambda node: len(by_node[node]))
            else:
                node = max(by_node, key=lambda node: len(by_node[node]))
            result[i].extend(by_node[node][:need])
            del by_node[node][:need]
            if not by_node[node]:
                del by_node[node]
    return result, node_of


def inputs(args):
    paths = [Path(p).resolve() for p in args.input]
    if len(paths) == 1 and paths[0].is_dir():
        ext = args.extension.lstrip('.')
        paths = sorted(p for p in paths[0].iterdir() if p.is_file() and p.name.endswith('.' + ext))
    elif any(not p.is_file() for p in paths):
        raise ValueError('--input requires one directory or a list of FASTA files')
    result, names = [], set()
    for p in sorted(paths):
        if p.stat().st_size == 0:
            log('Skipping empty input: ' + str(p))
            continue
        # Matches os.path.splitext, including the .fa component of .fa.gz inputs.
        name = p.stem
        if name in names:
            raise ValueError('Duplicate bin basename: ' + name)
        if 'Ω' in name or any(c.isspace() for c in name) or any(c in str(p) for c in ('\t', '\n', '\r')):
            raise ValueError('Unsupported bin identifier/path: ' + str(p))
        names.add(name)
        result.append((name, p))
    if not result:
        raise ValueError('No nonempty bins found; check --extension')
    return result


def write_schema(defaults, path):
    ordering = json.loads(Path(defaults.FEATURE_ORDER_LOCATION).read_text())
    mapping = json.loads(Path(defaults.PATH_CATEGORY_MAPPING_LOCATION).read_text())
    modules = json.loads(Path(defaults.MODULE_DEFINITION_LOCATION).read_text())
    expected = list('ACDEFGHIKLMNPQRSTVWY') + ['AALength', 'CDS']
    if ordering['Metadata'] != expected or list(modules) != ordering['KO_Modules']:
        raise ValueError('Unsupported CheckM2 feature ordering')
    indices = {ko: i for i, ko in enumerate(ordering['KO_Genes'])}
    with open(path, 'w') as f:
        for ko in indices:
            f.write('K\t' + ko + '\n')
        for category, kind in [('KO_Pathways', 'P'), ('KO_Modules', 'M'), ('KO_Categories', 'C')]:
            groups = {}
            if kind != 'M':
                for key, group in mapping[category].items():
                    groups.setdefault(group, []).append(mapping['Kegg_ID'][key])
            for group in ordering[category]:
                kos = modules[group] if kind == 'M' else groups[group]
                if not kos:
                    raise ValueError('Empty KEGG group: ' + group)
                selected = [str(indices[k]) for k in kos if k in indices]
                f.write('{}\t{}\t{}\t{}\n'.format(kind, group, len(kos), ','.join(selected)))
    return [c for category in ['Metadata', 'KO_Genes', 'KO_Pathways', 'KO_Modules', 'KO_Categories']
            for c in ordering[category]], len(indices) + len(expected)


def signatures(paths):
    return {str(p): sha256(p) for p in paths}


def annotation_paths(out, count):
    # CheckM2 1.1.0 only appends batch indices when there are multiple batches.
    directory = out / 'diamond_output'
    if count == 1:
        return [directory / 'DIAMOND_RESULTS.tsv']
    return [directory / 'DIAMOND_RESULTS_{}.tsv'.format(i) for i in range(count)]


def predict(args, defaults, out, feature_names, specific_length):
    # These are the reference numerical APIs, not the reference workflow.
    # Retaining them avoids changing floating-point kernels/rounding at thresholds.
    import numpy as np
    import pandas as pd
    from checkm2.modelProcessing import modelProcessor as Models
    from checkm2.modelPostprocessing import modelProcessor as Selector

    meta = pd.read_csv(out / 'metadata.tsv', sep='\t', float_precision='round_trip',
                       keep_default_na=False, dtype={'Name': str})
    vectors = np.fromfile(out / 'features.f64', dtype=np.float64).reshape(len(meta), len(feature_names))
    models = Models(args.threads)
    selector = Selector(args.threads)  # Reference data is loaded once, not per chunk.
    collected = []
    for chunk, start in enumerate(range(0, len(meta), 250), 1):
        x = vectors[start:start + 250]
        general, contamination = models.run_prediction_general(x)
        specific, scaled = models.run_prediction_specific(x, specific_length)
        completeness, _, chosen, cosine = selector.calculate_general_specific_ratio(
            x[:, 20], scaled, general, contamination, specific)
        frame = pd.DataFrame({'Name': meta['Name'].iloc[start:start + len(x)].values})
        if args.general or args.allmodels:
            frame['Completeness_General'] = np.round(general, 2)
        elif args.specific:
            frame['Completeness_Specific'] = np.round(specific, 2)
        else:
            frame['Completeness'] = np.round(completeness, 2)
        frame['Contamination'] = np.round(contamination, 2)
        if args.allmodels:
            frame['Completeness_Specific'] = np.round(specific, 2)
        if not args.general and not args.specific:
            frame['Completeness_Model_Used'] = chosen
        if not args.genes:
            fields = ['Translation_Table_Used', 'Coding_Density', 'Contig_N50', 'Average_Gene_Length',
                      'Genome_Size', 'GC_Content', 'Total_Coding_Sequences', 'Total_Contigs', 'Max_Contig_Length']
            for field in fields:
                values = meta[field].iloc[start:start + len(x)].values
                if field == 'Coding_Density':
                    values = np.round(values, 3)
                elif field == 'GC_Content':
                    values = np.round(values, 2)
                elif field == 'Contig_N50':
                    values = values.astype(np.int64)
                elif field == 'Average_Gene_Length':
                    values = values.astype(np.float64)
                frame[field] = values
        if args.dbg_cos:
            frame['Cosine_Similarity'] = np.round(cosine, 2)
        notes = []
        for g, s in zip(general, specific):
            delta = abs(float(g) - float(s))
            notes.append('None' if s < 50 or delta < 25 else
                         'Low confidence prediction - substantial ({}%) disagreement between completeness prediction models'.format(int(delta)))
        frame['Additional_Notes'] = notes
        collected.append(frame)
        if args.dbg_vectors:
            dump = pd.DataFrame(x, columns=feature_names)
            dump.insert(0, 'Name', frame['Name'].values)
            dump.to_pickle(out / ('feature_vectors_{}.pkl'.format(chunk)), protocol=4)
    result = pd.concat(collected, ignore_index=True).sort_values('Name')
    pending = out / 'quality_report.tsv.tmp'
    result.to_csv(pending, sep='\t', index=False)
    pending.replace(out / 'quality_report.tsv')
    if args.stdout:
        print(result.to_string(index=False, float_format=lambda x: '%.2f' % x))


def workflow(args):
    if sys.version_info < (3, 9):
        raise ValueError('Python >= 3.9 is required; use --python /path/to/checkm2/env/bin/python')
    import importlib.metadata
    start = time.monotonic()
    if args.threads < 1 or args.diamond_jobs < 0 or args.diamond_jobs > args.threads:
        raise ValueError('threads must be positive; diamond-jobs must be between 0 and threads')
    if args.force and args.resume:
        raise ValueError('--force and --resume are mutually exclusive')
    if args.ttable is not None and args.ttable not in (1,2,3,4,5,6,9,10,11,12,13,14,16,21,22,23,24,25,26,27,28,29,30,31,33):
        raise ValueError('Unsupported translation table')
    try:
        from checkm2.version import __version__
        from checkm2.defaultValues import DefaultValues as defaults
    except ImportError as e:
        raise ValueError('CheckM2 1.1.0 runtime is required; use --python /path/to/checkm2/env/bin/python') from e
    if __version__ != '1.1.0':
        raise ValueError('Only CheckM2 1.1.0 is supported, found ' + __version__)
    bins = inputs(args)
    database = args.database_path or os.environ.get('CHECKM2DB')
    if not database:
        config = Path(defaults.DB_LOCATION_DEFINITION)
        if config.is_file():
            database = json.loads(config.read_text()).get('DBPATH')
    if not database:
        raise ValueError('CheckM2 database is not configured. Set CHECKM2DB or use --database-path FILE.dmnd')
    db = Path(database).resolve()
    if not db.is_file():
        raise ValueError('Missing CheckM2 DIAMOND database: ' + str(db))
    prodigal = executable(args.prodigal, 'prodigal') if not args.genes else ''
    diamond = executable(args.diamond, 'diamond')
    output_path = Path(args.output_directory)
    if args.force and output_path.is_symlink():
        raise ValueError('Refusing to replace an output directory symlink')
    out = output_path.resolve()
    marker = out / 'rabbitbin_checkm2.json'
    if any(out == p or out in p.parents or out in p.resolve().parents for _, p in bins) or db == out or out in db.parents:
        raise ValueError('Output directory must not contain input data or the database')
    previous = json.loads(marker.read_text()) if marker.is_file() and not marker.is_symlink() else None
    owned = isinstance(previous, dict) and previous.get('workflow') == 'rabbitbin-checkm2-v1'
    if args.resume and (not owned or previous.get('status') != 'complete'):
        raise ValueError('Resume requires a successfully completed RabbitBin CheckM2 run')
    if prodigal:
        prodigal = tuned_executable(args, 'prodigal', prodigal, previous if args.resume else None)
    diamond = tuned_executable(args, 'diamond', diamond, previous if args.resume else None)
    if out.exists():
        if args.force and owned:
            shutil.rmtree(out)
        elif not args.resume:
            raise ValueError('Output exists. Use a new directory, or --force/--resume for a RabbitBin-owned output.')
    out.mkdir(parents=True, exist_ok=args.resume)
    asset_paths = [Path(p) for p in defaults.EXTERNAL_FILES_TO_VERIFY]
    # Database identity uses immutable-installation file metadata to avoid an
    # extra full scan of the multi-GB database on every run. Model/input hashes
    # and executable hashes are checked in full, including on resume.
    dbstat = db.stat()
    fingerprint = {
        'checkm2': __version__, 'driver_sha256': sha256(__file__),
        'input_sha256': signatures([p for _, p in bins]),
        'models_sha256': signatures(asset_paths),
        'executables_sha256': signatures([Path(p) for p in [args.native_exe, diamond, prodigal] if p]),
        'database': {'path': str(db), 'size': dbstat.st_size, 'mtime_ns': dbstat.st_mtime_ns,
                     'device': dbstat.st_dev, 'inode': dbstat.st_ino},
        'genes': args.genes, 'ttable': args.ttable, 'lowmem': args.lowmem,
        'reference_threads': args.threads,
    }
    if args.resume and previous.get('fingerprint') != fingerprint:
        raise ValueError('Resume rejected: input, executable, model, database or feature settings changed')
    record = {'workflow': 'rabbitbin-checkm2-v1', 'fingerprint': fingerprint, 'command': sys.argv, 'pid': os.getpid(),
              'python': sys.executable, 'status': 'running', 'stages_seconds': {},
              'packages': {p: importlib.metadata.version(p) for p in
                           ['checkm2', 'numpy', 'scipy', 'pandas', 'keras', 'tensorflow', 'lightgbm', 'scikit-learn']}}
    if args.resume:
        for filename, expected in previous.get('intermediates_sha256', {}).items():
            if not Path(filename).is_file() or sha256(filename) != expected:
                raise ValueError('Resume rejected: missing or modified intermediate ' + filename)
        if not previous.get('intermediates_sha256'):
            raise ValueError('Resume requires a successfully completed run with retained intermediates')
        record['intermediates_sha256'] = previous['intermediates_sha256']
    atomic_json(marker, record)
    manifest = out / 'bins.tsv'
    manifest.write_text(''.join('{}\t{}\n'.format(n,p) for n,p in bins))
    columns, specific_length = write_schema(defaults, out / 'schema.tsv')
    os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL', '3')
    os.environ['CUDA_VISIBLE_DEVICES'] = '-1'
    os.environ['KERAS_BACKEND'] = 'tensorflow'

    def native(operation, *options):
        subprocess.run([args.native_exe, '--checkm2-native', operation, '--out', str(out),
                        '--threads', str(args.threads)] + list(options), check=True)

    t = time.monotonic()
    if args.resume:
        log('Reusing verified protein and DIAMOND results')
    else:
        log('Native gene calling and metadata: {} bins, {} threads'.format(len(bins), args.threads))
        native('prepare', '--manifest', str(manifest), '--prodigal', prodigal,
               '--ttable', str(args.ttable or 0), '--genes', str(int(args.genes)))
    record['stages_seconds']['genes_metadata_queries'] = time.monotonic() - t
    atomic_json(marker, record)
    t = time.monotonic()
    queries = [Path(q) for q in (out / 'queries.tsv').read_text().splitlines()]
    allowed_cpus = sorted(os.sched_getaffinity(0))[:args.threads] if hasattr(os, 'sched_getaffinity') else []
    cpu_budget = len(allowed_cpus) or args.threads
    jobs = min(len(queries), args.diamond_jobs or max(1, cpu_budget // 24), cpu_budget)
    if jobs > 1 and not allowed_cpus:
        raise ValueError('Concurrent DIAMOND batches require Linux CPU affinity support')
    cpus_for = [max(1, cpu_budget // jobs)] * jobs
    if len(queries) == jobs and jobs > 1:
        # CPU allocation can change, but the DIAMOND --threads parameter cannot:
        # v2.1.11 derives its algorithm's seed partition bits from that parameter.
        sizes = [p.stat().st_size for p in queries]
        # Each batch scans the same reference, including a short last batch.
        # Split an eighth of the physical budget equally for this fixed work.
        fixed = max(1, cpu_budget // (8 * jobs))
        if not any(sizes):
            sizes = [1] * jobs
        total = sum(sizes)
        shares = [(cpu_budget - fixed * jobs) * size / total for size in sizes]
        cpus_for = [fixed + int(share) for share in shares]
        remainder = cpu_budget - sum(cpus_for)
        for i in sorted(range(jobs), key=lambda i: shares[i] - int(shares[i]), reverse=True)[:remainder]:
            cpus_for[i] += 1
    cpu_sets, node_of = search_cpu_sets(allowed_cpus, cpus_for)
    slots = queue.Queue()
    for cpus in cpu_sets:
        slots.put(cpus)
    annotations = annotation_paths(out, len(queries))
    record['diamond'] = {'jobs': jobs, 'reference_threads_per_batch': args.threads,
                         'worker_cpu_sets': cpu_sets, 'chunks': len(queries),
                         'version': subprocess.check_output([diamond, 'version'], text=True).strip()}
    import tempfile
    tmpbase = Path(args.tmpdir).resolve() if args.tmpdir else Path(tempfile.gettempdir())
    tmpbase.mkdir(parents=True, exist_ok=True)
    # Several concurrent searches can exhaust a small system /tmp even when
    # serial CheckM2 fits. This is a planning estimate, not a DIAMOND upper bound.
    scratch_estimate = 32 * sum(sorted((p.stat().st_size for p in queries), reverse=True)[:jobs]) + 2**30
    if not args.tmpdir and not os.environ.get('TMPDIR') and shutil.disk_usage(tmpbase).free < scratch_estimate:
        alternative = out / 'work'
        alternative.mkdir(exist_ok=True)
        if shutil.disk_usage(alternative).free > shutil.disk_usage(tmpbase).free:
            tmpbase = alternative
            log('Using output/work for scratch: system temporary space is too small for concurrent batches')
    record['diamond']['tmpdir'] = str(tmpbase)
    record['diamond']['scratch_estimate_bytes'] = scratch_estimate
    if not args.resume:
        log('DIAMOND: {} batches, {} simultaneous jobs; CPUs per worker {}; reference --threads {}'.format(
            len(queries), jobs, cpus_for, args.threads))
        active = {}
        assigned = {}
        schedule_lock = threading.Lock()
        aborted = threading.Event()
        launched = 0

        def release_worker(i):
            with schedule_lock:
                active.pop(i, None)
                assigned.pop(i, None)
                # Once every batch has launched, donate finished workers' CPUs
                # to the remaining searches, without touching --threads or any
                # algorithm parameter. Update all existing worker threads too.
                remaining = [(k, p) for k, p in sorted(active.items()) if p.poll() is None]
                if launched != len(queries) or not remaining or jobs == 1:
                    return
                # Keep each running process on its existing cores and add
                # only newly freed cores, preferring its current NUMA nodes.
                free = set(allowed_cpus).difference(*(assigned[k] for k, _ in remaining))
                while free:
                    k = min((k for k, _ in remaining), key=lambda k: (len(assigned[k]), k))
                    nodes = {node_of[cpu] for cpu in assigned[k]}
                    cpu = min(free, key=lambda c: (node_of[c] not in nodes, c))
                    assigned[k].add(cpu)
                    free.remove(cpu)
                allocations = []
                for k, process in remaining:
                    cpus = assigned[k]
                    try:
                        os.sched_setaffinity(process.pid, cpus)
                        for tid in os.listdir('/proc/{}/task'.format(process.pid)):
                            try:
                                os.sched_setaffinity(int(tid), cpus)
                            except ProcessLookupError:
                                pass
                    except (ProcessLookupError, FileNotFoundError):
                        continue
                    allocations.append(len(cpus))
                log('Reassigned CPUs to unfinished DIAMOND batches: ' + str(allocations))

        def search(i):
            nonlocal launched
            cpus = cpu_sets[i] if len(queries) == jobs else slots.get()
            try:
                with tempfile.TemporaryDirectory(prefix='rabbitbin-diamond-', dir=tmpbase) as tmp:
                    cmd = [diamond, 'blastp', '--outfmt', '6', '--max-target-seqs', '1',
                           '--query', str(queries[i]), '-o', str(annotations[i]), '--threads', str(args.threads),
                           '--db', str(db), '--query-cover', '80', '--subject-cover', '80',
                           '--id', '30', '--evalue', '1e-05', '--block-size', '0.5' if args.lowmem else '2.0',
                           '--tmpdir', tmp, '--quiet']
                    if jobs > 1:
                        cmd = [sys.executable, str(Path(__file__).resolve()), '--exec-affinity',
                               ','.join(map(str, cpus))] + cmd
                    log_path = out / 'logs' / ('diamond_{}.log'.format(i))
                    try:
                        with open(log_path, 'w') as f:
                            with schedule_lock:
                                if aborted.is_set():
                                    raise ValueError('Cancelled after another DIAMOND batch failed')
                                process = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT)
                                active[i] = process
                                assigned[i] = set(cpus)
                                launched += 1
                            status = process.wait()
                            if status:
                                aborted.set()
                                with schedule_lock:
                                    for other, child in active.items():
                                        if other != i and child.poll() is None:
                                            child.terminate()
                            release_worker(i)
                            if status:
                                raise subprocess.CalledProcessError(status, cmd)
                    except subprocess.CalledProcessError as e:
                        raise ValueError('DIAMOND batch {} failed ({}): {}'.format(
                            i, log_path, log_path.read_text(errors='replace')[-1500:])) from e
            finally:
                if len(queries) != jobs:
                    slots.put(cpus)
        with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = [pool.submit(search, i) for i in range(len(queries))]
            for future in concurrent.futures.as_completed(futures):
                future.result()
    record['stages_seconds']['diamond'] = time.monotonic() - t
    atomic_json(marker, record)
    (out / 'annotations.tsv').write_text(''.join(str(p) + '\n' for p in annotations))
    t = time.monotonic()
    native('features', '--schema', str(out / 'schema.tsv'), '--annotations', str(out / 'annotations.tsv'))
    record['stages_seconds']['native_features'] = time.monotonic() - t
    atomic_json(marker, record)
    t = time.monotonic()
    log('Running reference numerical model inference')
    predict(args, defaults, out, columns, specific_length)
    record['stages_seconds']['model_inference'] = time.monotonic() - t
    if args.remove_intermediates:
        for dirname in ('protein_files', 'diamond_output', 'work'):
            shutil.rmtree(out / dirname)
        (out / 'features.f64').unlink()
    else:
        record['intermediates_sha256'] = signatures(
            [out / 'metadata.tsv', out / 'queries.tsv'] + queries + annotations + sorted((out / 'protein_files').glob('*.faa')))
    record['status'] = 'complete'
    record['total_seconds'] = time.monotonic() - start
    atomic_json(marker, record)
    log('Finished in {:.2f}s: {}'.format(record['total_seconds'], out / 'quality_report.tsv'))


def main():
    args = parser().parse_args()
    try:
        workflow(args)
        return 0
    except (ValueError, OSError, subprocess.CalledProcessError, ImportError) as e:
        log('ERROR: ' + str(e))
        marker = Path(args.output_directory).resolve() / 'rabbitbin_checkm2.json'
        try:
            record = json.loads(marker.read_text())
            if (isinstance(record, dict) and record.get('workflow') == 'rabbitbin-checkm2-v1' and
                    record.get('pid') == os.getpid() and
                    record.get('status') == 'running' and record.get('command') == sys.argv):
                record.update(status='failed', error=str(e))
                atomic_json(marker, record)
        except (OSError, ValueError):
            pass
        return 1


if __name__ == '__main__':
    if len(sys.argv) >= 5 and sys.argv[1] == '--exec-affinity':
        os.sched_setaffinity(0, {int(c) for c in sys.argv[2].split(',')})
        os.execv(sys.argv[3], sys.argv[3:])
    sys.exit(main())
