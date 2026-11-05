"""Stage timings on archived inputs (not an end-to-end benchmark)."""
import argparse
import json
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'architecture_search_20261030'))
import numpy as np
import faiss
from threadpoolctl import threadpool_limits
import models


def main():
    p = argparse.ArgumentParser()
    p.add_argument('input', type=Path)
    p.add_argument('--threads', type=int, default=8)
    p.add_argument('--fast', action='store_true')
    p.add_argument('--output', type=Path)
    args = p.parse_args()
    start = time.monotonic()
    with np.load(args.input) as archive:
        data = dict(archive)
    report = {'read_s': time.monotonic() - start, 'threads': args.threads,
              'cached_diagnostic_only': True}
    if args.fast:
        from kernels import score_candidates
        models.score_candidates = score_candidates
    totals = {}
    def wrap(name):
        original = getattr(models, name)
        def timed(*a, **kw):
            t = time.monotonic()
            result = original(*a, **kw)
            totals[name] = totals.get(name, 0.) + time.monotonic() - t
            return result
        setattr(models, name, timed)
    for name in ('fit_parameters', 'candidates', 'score_candidates', 'calibrate_rejection'):
        wrap(name)
    faiss.omp_set_num_threads(args.threads)
    with threadpool_limits(limits=args.threads):
        labels, detail = models.fit_sparse(data, dict(iterations=6, balanced=True,
                                                     preserve=True, reject=True))
    report.update(detail)
    report['stages_s'] = totals
    report['total_s'] = time.monotonic() - start
    if args.output:
        np.save(str(args.output) + '.labels.npy', labels)
        args.output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
