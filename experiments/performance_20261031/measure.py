"""Measure wall, CPU seconds and simultaneous process-tree RSS (50 ms samples)."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import time
import psutil

p=argparse.ArgumentParser()
p.add_argument('--output',required=True,type=Path)
p.add_argument('--evict-inputs',nargs=2,type=Path,metavar=('ASSEMBLY','BAM_LIST'))
p.add_argument('command',nargs=argparse.REMAINDER)
args=p.parse_args()
command=args.command[1:] if args.command and args.command[0]=='--' else args.command
if not command:p.error('missing command')
args.output.parent.mkdir(parents=True,exist_ok=True)
evicted=[]
if args.evict_inputs:
    assembly,bam_list=args.evict_inputs
    paths=[assembly,*[Path(line.strip()) for line in bam_list.read_text().splitlines() if line.strip()]]
    for path in paths:
        with path.open('rb') as f:os.posix_fadvise(f.fileno(),0,0,os.POSIX_FADV_DONTNEED)
        evicted.append(str(path))
start=time.monotonic();peak=0;cpu={};samples=0;peak_processes=[];peak_at_s=0.;io_by_process={}
process=subprocess.Popen(command)
root=psutil.Process(process.pid)
while process.poll() is None:
    try:children=[root,*root.children(recursive=True)]
    except psutil.NoSuchProcess:children=[]
    rss=0;process_rss=[]
    for child in children:
        try:
            value=child.memory_info().rss;rss+=value
            process_rss.append(dict(pid=child.pid,rss_mib=value/1024**2,command=child.cmdline()))
            usage=child.cpu_times();cpu[child.pid]=usage.user+usage.system
            counters=child.io_counters()
            io_by_process[child.pid]=dict(read_bytes=counters.read_bytes,write_bytes=counters.write_bytes,
                                         command=child.cmdline())
        except (psutil.NoSuchProcess,psutil.AccessDenied):pass
    if rss>peak:
        peak=rss;peak_processes=process_rss;peak_at_s=time.monotonic()-start
    samples+=1
    time.sleep(.05)
wall=time.monotonic()-start
usage=resource.getrusage(resource.RUSAGE_CHILDREN)
report=dict(wall_s=wall,cpu_s=usage.ru_utime+usage.ru_stime,
            sampled_process_cpu_s=sum(cpu.values()),peak_tree_rss_mib=peak/1024**2,
            max_single_child_rss_mib=usage.ru_maxrss/1024,sample_period_s=.05,samples=samples,
            returncode=process.returncode,command=command,
            peak_at_s=peak_at_s,peak_processes=peak_processes,
            evicted_inputs=evicted,cache_policy='POSIX_FADV_DONTNEED for listed inputs before timer' if evicted else 'OS page cache unmanaged',
            io_by_process=io_by_process,input_block_operations=usage.ru_inblock,output_block_operations=usage.ru_oublock,
            note='RSS is summed across simultaneous processes and can count shared pages more than once. Input cache treatment is recorded in cache_policy; algorithm outputs are never reused.')
args.output.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report),flush=True)
raise SystemExit(process.returncode)
