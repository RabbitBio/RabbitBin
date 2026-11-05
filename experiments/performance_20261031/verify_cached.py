"""Compare optimized kernels to frozen outputs; timing excludes preprocessing."""
import json
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'architecture_search_20261030'))
from data import RESULTS, read_labels, write_labels
from kernels import select_bins

POOL = ['baseline','recruit_calibrated','mixture_preserve','merge_marker','native_edge80',
        'native_edge90','native_power2','native_split50','native_edge80_calibrated','native_edge90_calibrated']

report = []
for dataset in ('marine','plant_associated','strain_madness'):
    directory = RESULTS/dataset
    with np.load(directory/'model_inputs.npz') as archive:
        data = {key: archive[key] for key in ('names','lengths','markers','baseline')}
    partitions = {name: data['baseline'] if name == 'baseline' else read_labels(
        directory/'models'/(name+'.members.tsv'), data['names']) for name in POOL}
    labels, detail = select_bins(data, partitions)
    destination = Path('/home/bigssd/zt/runs/rabbitbin_performance_20261031/verification')
    destination.mkdir(parents=True, exist_ok=True)
    output = destination/(dataset+'.members.tsv')
    write_labels(output, data['names'], data['lengths'], labels)
    expected = directory/'models/ensemble_multiresolution.members.tsv'
    detail.update(dataset=dataset, identical_members=output.read_bytes()==expected.read_bytes(),
                  cached_diagnostic_only=True)
    del detail['accepted_sources']
    report.append(detail)
    print(json.dumps(detail), flush=True)
    if not detail['identical_members']:
        raise AssertionError(dataset+' changed bin membership')
(HERE/'kernel_verification.json').write_text(json.dumps(report, indent=2)+'\n')
