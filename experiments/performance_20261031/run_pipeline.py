#!/usr/bin/env python3
"""Uniform fast ensemble, from assembly + BAMs to final membership.

Every invocation uses a new output directory. No cached assembly features,
marker map or candidate partition is accepted as an input.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
import re
import signal
from pathlib import Path
import subprocess
import sys
import threading
import time

HERE=Path(__file__).resolve().parent
RABBITBIN=HERE.parents[1]/'build/src/rabbitbin'
FRAGMENT_MIN=2500
POOL=['baseline','recruit_calibrated','mixture_preserve','merge_marker','native_edge80',
      'native_edge90','native_power2','native_split50','native_edge80_calibrated','native_edge90_calibrated']


def run(args):
    start=time.monotonic()
    directory=args.output.resolve()
    directory.mkdir(parents=True,exist_ok=False)
    feature_threads=max(1,args.threads//8)
    marker_threads=max(1,args.threads*3//8)
    bam_threads=max(1,args.threads-marker_threads-feature_threads)
    model_threads=min(16,args.threads)
    calibration_threads=max(1,model_threads//2)
    graph_threads=max(bam_threads,args.threads-min(8,model_threads))
    native_threads=min(16,graph_threads)
    native_budget=directory/'native-thread-budget.txt'
    native_budget.write_text(str(bam_threads)+'\n')
    environment=dict(os.environ,OPENBLAS_NUM_THREADS=str(model_threads),
                     OMP_NUM_THREADS=str(model_threads),MKL_NUM_THREADS=str(model_threads),
                     RB_MODEL_THREADS=str(model_threads),OMP_WAIT_POLICY='PASSIVE',GOMP_SPINCOUNT='0')
    os.environ.update({k:environment[k] for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','RB_MODEL_THREADS','OMP_WAIT_POLICY','GOMP_SPINCOUNT')})
    commands=[];timings={};jobs=[];budget_errors=[];budget_worker=None
    def spawn(command,name,extra_env=None):
        command=list(map(str,command));commands.append(dict(stage=name,argv=command,environment_overrides=extra_env or {}))
        log=(directory/(name+'.log')).open('w')
        t=time.monotonic()
        timed=['/usr/bin/time','-f','wall_s=%e user_s=%U system_s=%S peak_kb=%M',
               '-o',str(directory/(name+'.time')),*command]
        proc=subprocess.Popen(timed,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,
                              env=environment if extra_env is None else dict(environment,**extra_env))
        job=proc,log,t,name
        jobs.append(job)
        return job
    def finish(job):
        proc,log,t,name=job
        status=proc.wait();log.close()
        if status:raise RuntimeError(f'{name} exited {status}: see {directory/(name+".log")}')
        timings[name]=float(dict(field.split('=') for field in
            (directory/(name+'.time')).read_text().strip().split() if '=' in field)['wall_s'])
    try:
        features=spawn([HERE/'bin/features',args.assembly,directory/'composition',1000,FRAGMENT_MIN,feature_threads,0], 'composition')
        markers=spawn([sys.executable,HERE/'seed_markers.py','--assembly',args.assembly,
                       '--output',directory/'markers.tsv','--threads',marker_threads], 'markers',dict(MALLOC_ARENA_MAX='2',MALLOC_MMAP_THRESHOLD_='131072',MALLOC_TRIM_THRESHOLD_='131072',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        base=spawn([RABBITBIN,'bin','--assembly',args.assembly,'--bam-list',args.bam_list,
                '--output',directory/'baseline','--threads',args.threads,
                '--phase-thread-budget-file',native_budget,'--seed',42,
                '--min-bin-size',200000,'--no-bin-fasta','--sketch-m',500,'--max-edges',200,
                '--dual-depth',5,'--min-contig-length',1000,'--export-candidates',directory,'--export-model-features',directory/'measurements.bin',
                '--export-fragment-depth',directory/'composition.halves','--fragment-min-length',FRAGMENT_MIN],
                   'baseline',dict(RB_DEPTH_PROF='1',RABBIT_DEPTH_SHARD_MULT='24'))
        # Only this statistical process changes its own memory policy. Native
        # and HMM children have already started and retain their normal policy.
        # Avoid direct huge-page compaction on short-lived NumPy temporaries;
        # no system-wide kernel setting is modified.
        os.environ['NUMPY_MADVISE_HUGEPAGE']='0'
        memory_policy=dict(numpy_madvise_hugepage=False,transparent_hugepages_disabled=False)
        # Importing the statistical stack overlaps independent input extraction.
        import numpy as np
        import faiss
        from threadpoolctl import threadpool_limits
        from prepare import prepare,prepare_composition,load_markers,load_composition
        import models
        import fast_models
        from data import write_labels
        from kernels import score_candidates,select_bins,thread_settings
        models.score_candidates=score_candidates
        faiss.omp_set_num_threads(model_threads)
        faiss.cvar.distance_compute_blas_threshold=2147483647
        finish(features)
        preload_start=time.monotonic()
        composition_tables={'whole':load_composition(directory/'composition'),
                            'halves':load_composition(directory/'composition.halves')}
        timings['preload_composition']=time.monotonic()-preload_start
        preprojected,composition_detail=prepare_composition(directory,min(8,model_threads),composition_tables.pop('whole'))
        # The projected arrays carry all ordinary-path composition information.
        # An identity mismatch reloads this invocation's own count file inside
        # prepare(); retaining a second whole-assembly matrix is unnecessary.
        timings['prepare_composition']=composition_detail['wall_s']
        def release_marker_budget():
            # Fresh per-run scheduling message, containing only a thread count.
            # Increase graph parallelism only after both independent extraction
            # jobs and assembly-only preparation have actually finished.
            try:
                if markers[0].wait()==0:
                    temporary=directory/'native-thread-budget.tmp'
                    temporary.write_text(str(graph_threads)+'\n')
                    temporary.replace(native_budget)
            except Exception as error:budget_errors.append(error)
        budget_worker=threading.Thread(target=release_marker_budget,daemon=True)
        budget_worker.start()
        # Only this invocation can create the completion token in its new directory.
        while not (directory/'measurements.bin').exists():
            if base[0].poll() is not None:
                finish(base)
                raise RuntimeError('native feature export did not complete')
            time.sleep(.02)
        data,prepare_detail=prepare(directory,min(8,model_threads),composition_tables,preprojected)
        prepare_detail['early_composition']=composition_detail
        del composition_tables,preprojected
        timings['prepare']=prepare_detail['wall_s']
        def read_partition(name):
            labels=np.fromfile(directory/(name+'.labels.i32'),dtype='<i4')
            if len(labels)!=len(data['names']):raise ValueError('candidate dimensions do not match measurements')
            return labels
        def wait_partition(name):
            path=directory/(name+'.labels.i32')
            while not path.exists():
                if base[0].poll() is not None:
                    finish(base)
                    if not path.exists():raise RuntimeError('missing candidate '+name)
                    break
                time.sleep(.01)
            return read_partition(name)
        # Initial/split outputs are atomically published before the other
        # native candidates finish. They are sufficient to start EM.
        data['split']=wait_partition('split')
        partitions={}
        details={}
        kernel_timings={}
        def timed_model_function(name):
            original=getattr(fast_models,name)
            def timed(*a,**kw):
                before=time.monotonic();result=original(*a,**kw)
                kernel_timings[name]=kernel_timings.get(name,0.)+time.monotonic()-before
                return result
            setattr(fast_models,name,timed)
        for name in ('fit_parameters','candidates','score_candidates','calibrate_rejection'):
            timed_model_function(name)
        faiss_threads=faiss.omp_get_max_threads()
        with threadpool_limits(limits=1,user_api="blas"):
            # FAISS and its OpenMP BLAS may share the runtime ICV. Apply the
            # query thread budget after BLAS limits, otherwise search can become serial.
            faiss.omp_set_num_threads(model_threads)
            faiss_threads=faiss.omp_get_max_threads()
            configs={
                'mixture_preserve':dict(iterations=6,balanced=True,preserve=True,reject=True,extra_recruit=True),
                'native_edge80_calibrated':dict(initial='native_edge80_core',recruit_only=True,iterations=1,balanced=True,reject=True),
                'native_edge90_calibrated':dict(initial='native_edge90_core',recruit_only=True,iterations=1,balanced=True,reject=True)}
            def save_partition(name,labels):
                # Equivalent to write_labels + read_labels: filter output-sized
                # bins, then number bins in first-appearance order. No TSV round trip.
                valid=labels>=0
                sizes=np.bincount(labels[valid],weights=data['lengths'][valid])
                labels=labels.copy();labels[np.flatnonzero(valid)[sizes[labels[valid]]<200000]]=-1
                valid=labels>=0
                values,first=np.unique(labels[valid],return_index=True)
                order=values[np.argsort(first)]
                mapping=np.full(int(labels.max(initial=-1))+1,-1,np.int32)
                mapping[order]=np.arange(len(order))
                labels[valid]=mapping[labels[valid]]
                partitions[name]=labels.astype(np.int32)
            def calibrated_cores():
                faiss.omp_set_num_threads(calibration_threads)
                thread_settings.threads=calibration_threads
                results=[]
                for name in ('native_edge80_calibrated','native_edge90_calibrated'):
                    config=configs[name]
                    local=dict(data)
                    local[config['initial']]=wait_partition(config['initial'])
                    labels,detail=fast_models.fit_sparse(local,config)
                    results.append((name,labels,detail))
                return results
            def available_model_threads():
                # split is already published: the native graph has completed,
                # and all remaining native stages use at most native_threads.
                reserved=calibration_threads
                if base[0].poll() is None:reserved+=native_threads
                if markers[0].poll() is None:reserved+=marker_threads
                count=min(32,args.threads,max(model_threads,args.threads-reserved))
                faiss.omp_set_num_threads(count)
                thread_settings.threads=count
                return count
            with concurrent.futures.ThreadPoolExecutor(max_workers=1) as executor:
                calibration=executor.submit(calibrated_cores)
                labels,detail=fast_models.fit_sparse(data,configs['mixture_preserve'],available_model_threads)
                save_partition('recruit_calibrated',detail.pop('_extra_recruit'))
                details['mixture_preserve']=detail;timings['mixture_preserve']=detail['wall_s']
                save_partition('mixture_preserve',labels)
                for name,labels,detail in calibration.result():
                    details[name]=detail;timings[name]=detail['wall_s']
                    save_partition(name,labels)
            finish(base)
            partitions['baseline']=read_partition('baseline')
            for name in ('native_edge80','native_edge90','native_power2','native_split50'):
                save_partition(name,read_partition(name))
            finish(markers)
            budget_worker.join()
            if budget_errors:raise RuntimeError('thread budget handoff failed') from budget_errors[0]
            load_markers(directory/'markers.tsv',data)
            merge,detail=models.merge_bins(data,dict(merge_distance=1.,floor=20000,markers=True))
            details['merge_marker']=detail;timings['merge_marker']=detail['wall_s']
            save_partition('merge_marker',merge)
            final,detail=select_bins(data,{name:partitions[name] for name in POOL})
            details['selection']=detail;timings['selection']=detail['wall_s']
            write_labels(directory/'final.members.tsv',data['names'],data['lengths'],final)
        marker_detail=json.loads((directory/'markers.tsv.json').read_text())
        marker_detail.pop('profile_timings',None)
        source_paths=[Path(__file__),HERE/'prepare.py',HERE/'fast_models.py',HERE/'kernels.py',HERE/'kernels.cpp',
                      HERE/'measure.py',HERE/'benchmark.py',HERE/'build.sh',
                      HERE/'seed_markers.py',HERE/'marker_seed.cpp',HERE/'marker_seed_index.h',
                      HERE/'build_hmm_backend.py',HERE/'hmm_backend.py',HERE/'hmm_scores.patch',
                      HERE/'bin/hmm/manifest.json',HERE/'bin/hmm/liblibhmmer.so',HERE/'bin/hmm/liblibeasel.so',
                      HERE/'features.cpp',HERE/'fasta_reader.h',
                      HERE/'bin/features',HERE/'bin/marker_seed',HERE/'bin/kernels.so',RABBITBIN,
                      HERE.parents[1]/'src/rabbitbin.cpp',HERE.parents[1]/'src/impl/rb_candidates.cpp',
                      HERE.parents[1]/'src/impl/rb_cluster.cpp',HERE.parents[1]/'src/impl/rb_fisher_cdf.h',
                      HERE.parents[1]/'src/rabbit_depth.cpp',HERE.parents[1]/'src/impl/rb_bgzf_cursor.h',
                      HERE.parents[1]/'src/impl/rb_split.cpp',HERE.parents[1]/'src/impl/rb_core_dots.h',
                      HERE.parents[1]/'src/impl/rb_label_history.h',
                      HERE.parents[1]/'src/impl/rb_bgzf_boundary.h',
                      HERE.parents[1]/'src/rabbitbam/BamReader.h',
                      HERE.parent/'architecture_search_20261030/models.py']
        provenance={str(path):hashlib.sha256(path.read_bytes()).hexdigest() for path in source_paths}
        native_phase_threads={phase:int(count) for phase,count in re.findall(
            r'Phase thread budget: (\w+) = (\d+)',(directory/'baseline.log').read_text())}
        report=dict(source_sha256=provenance,parameters=dict(min_contig=2500,min_small_contig=1000,
                    min_half=FRAGMENT_MIN,min_bin=200000,sketch_m=500,max_edges=200,dual_mapq=5,seed=42),
                    output_mode='membership table, same as RabbitBin default',
                    total_wall_s=time.monotonic()-start,stages_s=timings,details=details,
                    marker_extraction=marker_detail,representation=prepare_detail,
                    runtime_environment={key:environment[key] for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','RB_MODEL_THREADS','OMP_WAIT_POLICY','GOMP_SPINCOUNT')},
                    model_memory_policy=memory_policy,
                    calibration_threads=calibration_threads,
                    model_kernels_s=kernel_timings,faiss_threads=faiss_threads,thread_budget=args.threads,bam_threads=bam_threads,marker_threads=marker_threads,
                    feature_threads=feature_threads,model_threads=model_threads,native_threads=native_threads,
                    graph_threads_max=graph_threads,
                    native_phase_threads=native_phase_threads,
                    pool=POOL,commands=commands,end_to_end=True,gold_used=False,
                    input_contract='assembly + existing BAMs + fixed public HMM profiles; fresh output directory required',
                    timing_contract='measure.py wraps process startup through final outputs, including reference seed construction and every intermediate; read mapping is excluded',
                    intermediate_reuse=False,
                    assembly=str(args.assembly),bam_list=str(args.bam_list),
                    membership_sha256=hashlib.sha256((directory/'final.members.tsv').read_bytes()).hexdigest())
        (directory/'run.json').write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps({k:report[k] for k in ('total_wall_s','stages_s','marker_extraction','membership_sha256')}),flush=True)
    finally:
        for job in jobs:
            if job[0].poll() is None:
                os.killpg(job[0].pid,signal.SIGTERM);job[0].wait()
            if not job[1].closed:job[1].close()
        if budget_worker is not None:budget_worker.join()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--assembly',required=True,type=Path)
    parser.add_argument('--bam-list',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--threads',default=64,type=int)
    args=parser.parse_args()
    if args.threads<4:parser.error('at least four threads required by this experimental pipeline')
    args.assembly=args.assembly.resolve();args.bam_list=args.bam_list.resolve()
    run(args)
